import { Solver } from "./Solver";
import { backSubstitute, cholesky, forwardSubstitute, generalizedSymmetricEigen } from "./symmetricEigen";

/** A natural mode of free, undamped vibration. */
export interface Mode {
  /** Circular frequency omega [rad/s]. */
  omega: number;
  /** Frequency f = omega / 2pi [Hz]. */
  frequency: number;
  /** Period T = 1 / f [s]; Infinity for a mechanism, which has no stiffness to swing back. */
  period: number;
  /**
   * The shape, one value per code number like `LoadCase.r` (prescribed DOFs are 0). It is
   * mass-normalized (shape^T M shape = 1) and its largest component is positive. Read it through
   * `Node.getModeDisplacements` and `Beam2D.computeGlobalModeShape`.
   */
  shape: number[];
}

/**
 * Natural frequencies and modes of free vibration, K x = omega^2 M x. The mass is only what the
 * first load case places: point masses at nodes (`createNodalMass`) and masses along members
 * (`createBeamMass`, a consistent mass matrix per member). Nothing comes from the materials'
 * density. Supports are held; forces, temperatures and prescribed displacements play no part.
 *
 * DOFs without mass (a massless node, a rotation where no member carries mass) are condensed out
 * statically: with no inertia of their own they follow the masses at every instant. So there are as
 * many modes as free DOFs that carry mass, lowest first, and none without any mass. A member mass
 * is one element per member; divide a member to describe its higher modes.
 */
export class ModalSolver extends Solver {
  modes: Mode[] = [];

  /** Global stiffness and mass over all code numbers, free ones first. */
  assemble(): { k: number[][]; m: number[][] } {
    const size = this.neq + this.pneq;
    const k = Array.from({ length: size }, () => Array.from({ length: size }, () => 0));
    const m = Array.from({ length: size }, () => Array.from({ length: size }, () => 0));

    for (const el of this.domain.elements.values()) {
      const ke = el.computeStiffness().toArray() as number[][];
      const loc: number[] = el.getLocationArray();
      loc.forEach((r, i) => loc.forEach((c, j) => (k[r][c] += ke[i][j])));
    }
    const { nodalMassList, elementMassList } = this.loadCases[0];
    for (const mass of [...nodalMassList, ...elementMassList]) {
      const me = mass.computeMassMatrix();
      const loc = mass.getLocationArray();
      loc.forEach((r, i) => loc.forEach((c, j) => (m[r][c] += me[i][j])));
    }
    return { k, m };
  }

  solve(): void {
    this.modes = [];
    if (!this.codeNumberGenerated) this.generateCodeNumbers();
    const { k, m } = this.assemble();

    const masses: number[] = [];
    const massless: number[] = [];
    for (let i = 0; i < this.neq; i++) {
      // M is positive semidefinite: a zero on its diagonal means a zero row.
      if (m[i][i] > 0) masses.push(i);
      // A rotation only hinged member ends meet (a pin-jointed truss) has no stiffness at all and
      // takes no part; condensing it would divide by zero.
      else if (k[i].some((x) => x !== 0)) massless.push(i);
    }
    if (masses.length === 0) return;

    const block = (rows: number[], cols: number[], a = k) => rows.map((r) => cols.map((c) => a[r][c]));
    const kmm = block(masses, masses);
    // x_s = -K_ss^-1 K_sm x_m, and the masses feel K* = K_mm - K_ms K_ss^-1 K_sm.
    let follow: number[][] = [];
    if (massless.length > 0) {
      let l: number[][];
      try {
        l = cholesky(block(massless, massless));
      } catch {
        throw new RangeError("The structure is a mechanism where it carries no mass");
      }
      follow = backSubstitute(l, forwardSubstitute(l, block(massless, masses)));
      const ksm = block(massless, masses);
      for (let i = 0; i < masses.length; i++) {
        for (let j = 0; j < masses.length; j++) {
          let s = 0;
          for (let r = 0; r < massless.length; r++) s += ksm[r][i] * follow[r][j];
          kmm[i][j] -= s;
        }
      }
    }

    const { values, vectors } = generalizedSymmetricEigen(kmm, block(masses, masses, m));

    this.modes = values.map((lambda, i) => {
      // A mechanism comes out at (numerically) zero, possibly a hair below it.
      const omega = Math.sqrt(Math.max(lambda, 0));
      const frequency = omega / (2 * Math.PI);
      const shape = Array.from({ length: this.neq + this.pneq }, () => 0);
      const xm = vectors[i];
      masses.forEach((code, j) => (shape[code] = xm[j]));
      massless.forEach((code, r) => (shape[code] = -follow[r].reduce((s, f, j) => s + f * xm[j], 0)));
      const largest = shape.reduce((best, x) => (Math.abs(x) > Math.abs(best) ? x : best), 0);
      if (largest < 0) shape.forEach((x, j) => (shape[j] = -x));
      return { omega, frequency, period: 1 / frequency, shape };
    });
  }
}
