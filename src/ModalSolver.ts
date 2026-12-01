import { Solver } from "./Solver";
import { generalizedSymmetricEigen } from "./symmetricEigen";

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
 * Natural frequencies and modes of free vibration: K x = omega^2 M x over the free DOFs. Supports
 * are held fixed; loads, temperatures and prescribed displacements play no part. Mass comes from the
 * materials' density `d` [kg/m3] and the cross sections' area.
 *
 * The problem is solved directly and in full, so `modes` holds as many modes as there are free DOFs
 * with mass, lowest first. Only the lower ones are accurate: refine the members to trust more.
 */
export class ModalSolver extends Solver {
  /** A diagonal (lumped) mass matrix instead of the consistent one. */
  lumpedMass = false;
  modes: Mode[] = [];

  /** Global stiffness and mass over all code numbers, free ones first. */
  assemble(): { k: number[][]; m: number[][] } {
    const size = this.neq + this.pneq;
    const k = Array.from({ length: size }, () => Array.from({ length: size }, () => 0));
    const m = Array.from({ length: size }, () => Array.from({ length: size }, () => 0));

    for (const el of this.domain.elements.values()) {
      const ke = el.computeStiffness().toArray() as number[][];
      const me = el.computeMassMatrix(this.lumpedMass).toArray() as number[][];
      const loc: number[] = el.getLocationArray();
      loc.forEach((r, i) => {
        loc.forEach((c, j) => {
          k[r][c] += ke[i][j];
          m[r][c] += me[i][j];
        });
      });
    }
    return { k, m };
  }

  solve(): void {
    this.modes = [];
    if (!this.codeNumberGenerated) this.generateCodeNumbers();
    const { k, m } = this.assemble();

    // A rotation that only hinged member ends meet (a pin-jointed truss) has neither stiffness nor
    // mass; it takes no part in any mode and would make M singular, so it is left out.
    const scale = Math.max(...Array.from({ length: this.neq }, (_, i) => Math.abs(m[i][i])), 0);
    const active: number[] = [];
    for (let i = 0; i < this.neq; i++) {
      if (m[i][i] > 1e-14 * scale) {
        active.push(i);
      } else if (k[i][i] !== 0) {
        throw new RangeError("A free DOF has stiffness but no mass: check the materials' density");
      }
    }

    const sub = (a: number[][]) => active.map((r) => active.map((c) => a[r][c]));
    const { values, vectors } = generalizedSymmetricEigen(sub(k), sub(m));

    this.modes = values.map((lambda, i) => {
      // A mechanism comes out at (numerically) zero, possibly a hair below it.
      const omega = Math.sqrt(Math.max(lambda, 0));
      const frequency = omega / (2 * Math.PI);
      const shape = Array.from({ length: this.neq + this.pneq }, () => 0);
      const vector = vectors[i];
      const largest = vector.reduce((best, x) => (Math.abs(x) > Math.abs(best) ? x : best), 0);
      const sign = largest < 0 ? -1 : 1;
      active.forEach((code, j) => (shape[code] = sign * vector[j]));
      return { omega, frequency, period: 1 / frequency, shape };
    });
  }
}
