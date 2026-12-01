import * as math from "mathjs";
import { describe, expect, test } from "vitest";
import { Beam2D, DofID, ModalSolver, type LabelType } from ".";

// Steel, and a section slender enough that bending comes well below the axial modes.
const E = 210e9;
const RHO = 7850;
const A = 0.01;
const I = 1e-6;
/** Shear stiffness large enough that the members don't deform in shear (Euler-Bernoulli). */
const RIGID_SHEAR = 1e30;

/** sqrt(EI / rho A), so omega = (beta L)^2 / L^2 * this for a uniform beam. */
const BENDING = Math.sqrt((E * I) / (RHO * A));

interface BeamOptions {
  length?: number;
  elements?: number;
  /** Angle of the member from the x axis [rad], measured towards z. */
  angle?: number;
  /** DOFs held at the first and the last node, and at every node in between. */
  start: DofID[];
  end: DofID[];
  inner?: DofID[];
  g?: number;
  k?: number;
  hingeAt?: { element: number; end: 0 | 1 };
  lumpedMass?: boolean;
}

/** A straight beam divided into equal members, nodes 0..n. */
function beam(options: BeamOptions): ModalSolver {
  const { length = 10, elements = 20, angle = 0, start, end, inner = [] } = options;
  const solver = new ModalSolver();
  solver.lumpedMass = options.lumpedMass ?? false;
  const { domain } = solver;
  domain.createMaterial(1, { e: E, g: options.g ?? RIGID_SHEAR, alpha: 0, d: RHO });
  domain.createCrossSection(1, { a: A, iy: I, iz: I, dyz: 0, h: 0.1, k: options.k ?? 1, j: I });
  for (let i = 0; i <= elements; i++) {
    const s = (length * i) / elements;
    const bcs = i === 0 ? start : i === elements ? end : inner;
    domain.createNode(i, [s * Math.cos(angle), 0, s * Math.sin(angle)], bcs);
  }
  for (let i = 0; i < elements; i++) {
    const hinges: [boolean, boolean] = [false, false];
    if (options.hingeAt?.element === i) hinges[options.hingeAt.end] = true;
    domain.createBeam2D(i, [i, i + 1], 1, 1, hinges);
  }
  solver.solve();
  return solver;
}

const omegas = (solver: ModalSolver) => solver.modes.map((m) => m.omega);

function expectRelative(actual: number, expected: number, tolerance: number) {
  expect(Math.abs((actual - expected) / expected)).toBeLessThan(tolerance);
}

const FIXED = [DofID.Dx, DofID.Dz, DofID.Ry];
const PIN = [DofID.Dx, DofID.Dz];
/** Holding x everywhere leaves only bending, so the modes can be compared one by one. */
const AXIALLY_HELD = [DofID.Dx];

describe("element mass matrix", () => {
  const solver = new ModalSolver();
  const { domain } = solver;
  domain.createMaterial(1, { e: E, g: RIGID_SHEAR, alpha: 0, d: RHO });
  domain.createCrossSection(1, { a: A, iy: I, iz: I, dyz: 0, h: 0.1, k: 1, j: I });
  domain.createNode(1, [0, 0, 0], []);
  domain.createNode(2, [3, 0, 4], []);
  const member = domain.createBeam2D(1, [1, 2], 1, 1) as Beam2D;
  const l = 5;
  const mass = RHO * A * l;

  test("a slender member's consistent mass is the classic rho A l / 420 matrix", () => {
    // Rotations are phi = -w', which flips the signs of the coupling terms against the usual table.
    const classic = math.multiply(
      mass / 420,
      math.matrix([
        [140, 0, 0, 70, 0, 0],
        [0, 156, -22 * l, 0, 54, 13 * l],
        [0, -22 * l, 4 * l * l, 0, -13 * l, -3 * l * l],
        [70, 0, 0, 140, 0, 0],
        [0, 54, -13 * l, 0, 156, 22 * l],
        [0, 13 * l, -3 * l * l, 0, 22 * l, 4 * l * l],
      ])
    ) as math.Matrix;
    const local = member.computeLocalMassMatrix();
    for (let i = 0; i < 6; i++) {
      for (let j = 0; j < 6; j++) expect(local.get([i, j])).toBeCloseTo(classic.get([i, j]), 6);
    }
  });

  test.each([false, true])(
    "moving a member as a rigid body in x or z carries its whole mass (lumped: %s)",
    (lumped) => {
      const m = member.computeMassMatrix(lumped);
      for (const u of [
        [1, 0, 0, 1, 0, 0],
        [0, 1, 0, 0, 1, 0],
      ]) {
        expect(math.dot(u, math.multiply(m, u) as math.Matrix)).toBeCloseTo(mass, 8);
      }
    }
  );

  test("a member hinged at both ends has the mass of a bar turning rigidly: rho A l / 6 [2 1; 1 2]", () => {
    member.hinges = [true, true];
    const local = member.computeLocalMassMatrix();
    member.hinges = [false, false];
    expect(local.get([1, 1])).toBeCloseTo(mass / 3, 8);
    expect(local.get([1, 4])).toBeCloseTo(mass / 6, 8);
    expect(local.get([4, 4])).toBeCloseTo(mass / 3, 8);
    for (const i of [2, 5]) {
      for (let j = 0; j < 6; j++) expect(local.get([i, j])).toBe(0);
    }
  });
});

describe("hand calculations with one member", () => {
  // A bar along x, held at its start, free to stretch at its end: K = EA/L, so omega^2 = K/M.
  const bar = (lumpedMass: boolean) =>
    beam({ length: 2, elements: 1, start: FIXED, end: [DofID.Dz, DofID.Ry], lumpedMass });

  test("consistent mass: M = rho A L / 3, omega^2 = 3 E / (rho L^2)", () => {
    const [mode] = bar(false).modes;
    expect(mode.omega ** 2).toBeCloseTo((3 * E) / (RHO * 4), 3);
    expect(mode.frequency).toBeCloseTo(mode.omega / (2 * Math.PI), 12);
    expect(mode.period).toBeCloseTo(1 / mode.frequency, 15);
  });

  test("lumped mass: M = rho A L / 2, omega^2 = 2 E / (rho L^2)", () => {
    const [mode] = bar(true).modes;
    expect(mode.omega ** 2).toBeCloseTo((2 * E) / (RHO * 4), 3);
  });

  test("the shape is mass-normalized and positive: x^T M x = 1", () => {
    const solver = bar(false);
    const [mode] = solver.modes;
    const tip = solver.domain.getNode(1).getModeDisplacements(mode, [DofID.Dx, DofID.Dz, DofID.Ry]);
    expect(tip[0]).toBeCloseTo(1 / Math.sqrt((RHO * A * 2) / 3), 12);
    expect(tip[1]).toBe(0);
    expect(tip[2]).toBe(0);
  });
});

describe("closed-form frequencies of uniform beams", () => {
  test("a fixed-free bar stretching: omega = (2n - 1) pi / 2L sqrt(E / rho)", () => {
    const solver = beam({ start: FIXED, end: [DofID.Dz, DofID.Ry], inner: [DofID.Dz, DofID.Ry] });
    const wave = Math.sqrt(E / RHO);
    [1, 2, 3].forEach((n, i) => expectRelative(solver.modes[i].omega, ((2 * n - 1) * Math.PI * wave) / 20, 1e-2));
  });

  test("a simply supported beam: omega = (n pi / L)^2 sqrt(EI / rho A)", () => {
    const solver = beam({ start: PIN, end: PIN, inner: AXIALLY_HELD });
    [1, 2, 3, 4].forEach((n, i) => expectRelative(solver.modes[i].omega, ((n * Math.PI) / 10) ** 2 * BENDING, 2e-4));
  });

  test("a cantilever: beta L = 1.875104, 4.694091, 7.854757", () => {
    const solver = beam({ start: FIXED, end: AXIALLY_HELD, inner: AXIALLY_HELD });
    [1.875104069, 4.694091133, 7.854757438].forEach((bl, i) =>
      expectRelative(solver.modes[i].omega, (bl / 10) ** 2 * BENDING, 3e-5)
    );
  });

  test("a beam fixed at both ends: beta L = 4.730041, 7.853205", () => {
    const solver = beam({ start: FIXED, end: FIXED, inner: AXIALLY_HELD });
    [4.730040745, 7.853204624].forEach((bl, i) =>
      expectRelative(solver.modes[i].omega, (bl / 10) ** 2 * BENDING, 3e-5)
    );
  });

  test("a deep simply supported beam: shear lowers omega^2 by 1 + EI (n pi / L)^2 / kGA", () => {
    const g = 81e9;
    const k = 5 / 6;
    // A short, deep member: the first frequency without shear would be 7% too high.
    const iy = 2e-4;
    const solver = new ModalSolver();
    const { domain } = solver;
    domain.createMaterial(1, { e: E, g, alpha: 0, d: RHO });
    domain.createCrossSection(1, { a: A, iy, iz: iy, dyz: 0, h: 0.5, k, j: iy });
    const n = 40;
    const length = 2;
    for (let i = 0; i <= n; i++)
      domain.createNode(i, [(length * i) / n, 0, 0], i === 0 || i === n ? PIN : AXIALLY_HELD);
    for (let i = 0; i < n; i++) domain.createBeam2D(i, [i, i + 1], 1, 1);
    solver.solve();

    [1, 2].forEach((mode, i) => {
      const kn = (mode * Math.PI) / length;
      const omega2 = (E * iy * kn ** 4) / (RHO * A * (1 + (E * iy * kn ** 2) / (k * g * A)));
      expectRelative(solver.modes[i].omega, Math.sqrt(omega2), 5e-4);
    });
  });
});

describe("convergence", () => {
  // Every frequency comes out above the exact one (a consistent mass gives an upper bound), and the
  // error falls with the element length h as h^4 in bending and h^2 in stretching.
  const error = (elements: number, axial: boolean) => {
    const solver = axial
      ? beam({ elements, start: FIXED, end: [DofID.Dz, DofID.Ry], inner: [DofID.Dz, DofID.Ry] })
      : beam({ elements, start: FIXED, end: AXIALLY_HELD, inner: AXIALLY_HELD });
    const exact = axial ? (Math.PI / 20) * Math.sqrt(E / RHO) : (1.875104069 / 10) ** 2 * BENDING;
    return (solver.modes[0].omega - exact) / exact;
  };

  test("bending: h^4", () => {
    const [coarse, fine] = [error(4, false), error(8, false)];
    expect(fine).toBeGreaterThan(0);
    expect(coarse / fine).toBeGreaterThan(14);
    expect(coarse / fine).toBeLessThan(17);
  });

  test("stretching: h^2", () => {
    const [coarse, fine] = [error(4, true), error(8, true)];
    expect(fine).toBeGreaterThan(0);
    expect(coarse / fine).toBeGreaterThan(3.8);
    expect(coarse / fine).toBeLessThan(4.2);
  });
});

describe("frames", () => {
  test("turning the structure changes none of its frequencies", () => {
    const flat = omegas(beam({ elements: 8, start: FIXED, end: [] }));
    const turned = omegas(beam({ elements: 8, angle: Math.PI / 6, start: FIXED, end: [] }));
    expect(turned).toHaveLength(24);
    turned.forEach((omega, i) => expectRelative(omega, flat[i], 1e-8));
  });

  test("a supported node with rotated axes: a roller across an inclined beam", () => {
    // The beam runs at 30 degrees; a roller at its end held perpendicular to it, given in the node's
    // rotated axes, has to give the same modes as the flat beam on a plain roller.
    const angle = Math.PI / 6;
    const solver = new ModalSolver();
    const { domain } = solver;
    domain.createMaterial(1, { e: E, g: RIGID_SHEAR, alpha: 0, d: RHO });
    domain.createCrossSection(1, { a: A, iy: I, iz: I, dyz: 0, h: 0.1, k: 1, j: I });
    const n = 10;
    for (let i = 0; i <= n; i++) {
      domain.createNode(i, [Math.cos(angle) * i, 0, Math.sin(angle) * i], i === 0 ? PIN : i === n ? [DofID.Dz] : []);
    }
    domain.getNode(n).updateLcs({ locx: [Math.cos(angle), 0, Math.sin(angle)], locy: [0, 1, 0] });
    for (let i = 0; i < n; i++) domain.createBeam2D(i, [i, i + 1], 1, 1);
    solver.solve();

    const flat = beam({ elements: n, start: PIN, end: [DofID.Dz] });
    expect(solver.modes).toHaveLength(flat.modes.length);
    solver.modes.forEach((mode, i) => expectRelative(mode.omega, flat.modes[i].omega, 1e-8));
  });

  test("a hinge at midspan of a fixed-fixed beam: each half swings as a cantilever, then as fixed-pinned", () => {
    // Symmetric modes have no shear at the hinge (cantilevers, beta a = 1.8751); antisymmetric ones no
    // deflection there (fixed-pinned, beta a = 3.9266).
    const solver = beam({ start: FIXED, end: FIXED, inner: AXIALLY_HELD, hingeAt: { element: 9, end: 1 } });
    expectRelative(solver.modes[0].omega, (1.875104069 / 5) ** 2 * BENDING, 3e-5);
    expectRelative(solver.modes[1].omega, (3.926602312 / 5) ** 2 * BENDING, 3e-5);
  });

  test("hinges where the moment is zero anyway leave a simply supported beam's frequencies", () => {
    const plain = omegas(beam({ start: PIN, end: PIN, inner: AXIALLY_HELD }));
    const hinged = beam({ start: PIN, end: PIN, inner: AXIALLY_HELD, hingeAt: { element: 0, end: 0 } });
    // The hinge takes the support's rotation out of the problem: one mode fewer.
    expect(hinged.modes).toHaveLength(plain.length - 1);
    hinged.modes.slice(0, 3).forEach((mode, i) => expectRelative(mode.omega, plain[i], 1e-4));
  });

  test("a pin-jointed bar: the rotations no member holds drop out, and a mechanism has omega 0", () => {
    const solver = new ModalSolver();
    const { domain } = solver;
    domain.createMaterial(1, { e: E, g: RIGID_SHEAR, alpha: 0, d: RHO });
    domain.createCrossSection(1, { a: A, iy: I, iz: I, dyz: 0, h: 0.1, k: 1, j: I });
    domain.createNode("a", [0, 0, 0], PIN);
    domain.createNode("b", [2, 0, 0], []);
    domain.createBeam2D(1, ["a", "b"], 1, 1, [true, true]);
    solver.solve();

    // Left: x and z at b. The bar turns freely about a, and stretches with omega^2 = 3E / rho L^2.
    expect(solver.modes).toHaveLength(2);
    const [mechanism, axial] = solver.modes;
    expect(mechanism.omega).toBeLessThan(1e-3);
    expect(mechanism.period).toBeGreaterThan(1e3);
    expect(domain.getNode("b").getModeDisplacements(mechanism, [DofID.Dz])[0]).toBeCloseTo(
      1 / Math.sqrt((RHO * A * 2) / 3),
      9
    );
    expect(axial.omega ** 2).toBeCloseTo((3 * E) / (RHO * 4), 3);
    expect(domain.getNode("b").getModeDisplacements(axial, [DofID.Ry])).toEqual([0]);
  });

  test("lumped mass converges to the same cantilever frequency", () => {
    const solver = beam({ elements: 40, start: FIXED, end: AXIALLY_HELD, inner: AXIALLY_HELD, lumpedMass: true });
    expectRelative(solver.modes[0].omega, (1.875104069 / 10) ** 2 * BENDING, 1e-3);
  });

  test("a member without density is refused", () => {
    const solver = new ModalSolver();
    const { domain } = solver;
    domain.createMaterial(1, { e: E, g: RIGID_SHEAR, alpha: 0, d: 0 });
    domain.createCrossSection(1, { a: A, iy: I, iz: I, dyz: 0, h: 0.1, k: 1, j: I });
    domain.createNode(1, [0, 0, 0], FIXED);
    domain.createNode(2, [1, 0, 0], []);
    domain.createBeam2D(1, [1, 2], 1, 1);
    expect(() => solver.solve()).toThrow(/no mass/);
  });
});

describe("mode shapes", () => {
  const solver = beam({ elements: 10, start: FIXED, end: AXIALLY_HELD, inner: AXIALLY_HELD });
  const elements = [...solver.domain.elements.values()] as Beam2D[];

  test("the first cantilever mode follows the closed-form shape", () => {
    const bl = 1.875104069;
    const sigma = (Math.cosh(bl) + Math.cos(bl)) / (Math.sinh(bl) + Math.sin(bl));
    const exact = (x: number) => {
      const b = (bl * x) / 10;
      return Math.cosh(b) - Math.cos(b) - sigma * (Math.sinh(b) - Math.sin(b));
    };
    const mode = solver.modes[0];
    const tip = solver.domain.getNode(10).getModeDisplacements(mode, [DofID.Dz])[0];
    elements.forEach((element, e) => {
      const { u, w } = element.computeGlobalModeShape(mode, 4);
      w.forEach((wi, i) => expect(wi / tip).toBeCloseTo(exact(e + i / 4) / exact(10), 5));
      u.forEach((ui) => expect(ui).toBe(0));
    });
  });

  test("the shape is continuous from member to member and matches the nodes", () => {
    const mode = solver.modes[2];
    elements.forEach((element, e) => {
      const { w } = element.computeGlobalModeShape(mode, 3);
      const [start, end] = [e, e + 1].map((n) => solver.domain.getNode(n as LabelType));
      expect(w[0]).toBeCloseTo(start.getModeDisplacements(mode, [DofID.Dz])[0], 14);
      expect(w[3]).toBeCloseTo(end.getModeDisplacements(mode, [DofID.Dz])[0], 14);
    });
  });

  test("modes are orthogonal through the mass and stiffness: x_i^T K x_j = omega_i^2 delta_ij", () => {
    const { k, m } = solver.assemble();
    const times = (a: number[][], x: number[]) => a.map((row) => row.reduce((s, v, j) => s + v * x[j], 0));
    const dot = (x: number[], y: number[]) => x.reduce((s, v, i) => s + v * y[i], 0);
    solver.modes.slice(0, 5).forEach((a, i) => {
      solver.modes.slice(0, 5).forEach((b, j) => {
        expect(dot(a.shape, times(m, b.shape))).toBeCloseTo(i === j ? 1 : 0, 9);
        expect(dot(a.shape, times(k, b.shape)) / a.omega ** 2).toBeCloseTo(i === j ? 1 : 0, 6);
      });
    });
  });

  test("hinge rotations are recovered: the shape stays smooth on the stiff side of a hinge", () => {
    const hinged = beam({ start: FIXED, end: FIXED, inner: AXIALLY_HELD, hingeAt: { element: 9, end: 1 } });
    const member = hinged.domain.elements.get("9") as Beam2D;
    const ends = member.computeModeEndDisplacement(hinged.modes[0]);
    // Symmetric first mode: the hinged end turns opposite to the mirrored member's matching end (the
    // two halves are meshed alike but not identically, the hinge being on one side's member).
    const mirror = (hinged.domain.elements.get("10") as Beam2D).computeModeEndDisplacement(hinged.modes[0]);
    expect(Math.abs(ends[5])).toBeGreaterThan(0.01);
    expectRelative(ends[5], -mirror[2], 1e-3);
  });
});
