import { describe, expect, test } from "vitest";
import * as math from "mathjs";
import { Beam2D, DofID, ModalSolver } from ".";

const E = 210e9;
const A = 0.01;
const I = 1e-5;
/** Shear stiffness large enough that the members don't deform in shear (Euler-Bernoulli). */
const RIGID_SHEAR = 1e30;

const FIXED = [DofID.Dx, DofID.Dz, DofID.Ry];
const PIN = [DofID.Dx, DofID.Dz];

function model(): ModalSolver {
  const solver = new ModalSolver();
  solver.domain.createMaterial(1, { e: E, g: RIGID_SHEAR, alpha: 0, d: 7850 });
  solver.domain.createCrossSection(1, { a: A, iy: I, iz: I, dyz: 0, h: 0.1, k: 1, j: I });
  return solver;
}

function expectRelative(actual: number, expected: number, tolerance = 1e-9) {
  expect(Math.abs((actual - expected) / expected)).toBeLessThan(tolerance);
}

describe("one mass, by hand", () => {
  test("on a cantilever's tip: bending omega^2 = 3EI / mL^3, stretching EA / mL", () => {
    const solver = model();
    const { domain } = solver;
    const [l, m] = [3, 500];
    domain.createNode(1, [0, 0, 0], FIXED);
    domain.createNode(2, [l, 0, 0], []);
    domain.createBeam2D(1, [1, 2], 1, 1);
    solver.loadCases[0].createNodalMass(2, m);
    solver.solve();

    expect(solver.modes).toHaveLength(2);
    const [bending, axial] = solver.modes;
    expectRelative(bending.omega ** 2, (3 * E * I) / (m * l ** 3));
    expectRelative(axial.omega ** 2, (E * A) / (m * l));
    expectRelative(bending.frequency, bending.omega / (2 * Math.PI), 1e-15);
    expectRelative(bending.period, 1 / bending.frequency, 1e-15);

    // Mass-normalized: m w^2 = 1. The tip also turns, as the condensed rotation says it must.
    const [u, w, phi] = domain.getNode(2).getModeDisplacements(bending, FIXED);
    expect(u).toBeCloseTo(0, 14);
    expect(w).toBeCloseTo(1 / Math.sqrt(m), 14);
    // A tip load bends a cantilever to a tip slope of 3w / 2l, and phi = -w'.
    expect(phi).toBeCloseTo((-3 * w) / (2 * l), 12);
  });

  test("at midspan of a simply supported beam: omega^2 = 48EI / mL^3", () => {
    const solver = model();
    const { domain } = solver;
    const [l, m] = [6, 2000];
    domain.createNode("a", [0, 0, 0], PIN);
    domain.createNode("c", [l / 2, 0, 0], []);
    domain.createNode("b", [l, 0, 0], [DofID.Dz]);
    domain.createBeam2D(1, ["a", "c"], 1, 1);
    domain.createBeam2D(2, ["c", "b"], 1, 1);
    solver.loadCases[0].createNodalMass("c", m);
    solver.solve();

    const [bending, axial] = solver.modes;
    expectRelative(bending.omega ** 2, (48 * E * I) / (m * l ** 3));
    // Along the beam only the half to the pin holds it: EA / (l/2).
    expectRelative(axial.omega ** 2, (2 * E * A) / (m * l));
  });

  test("in a portal frame with a stiff beam: sway omega^2 = 24EI / h^3 over both masses", () => {
    const solver = model();
    const { domain } = solver;
    // A rigid beam, and columns that don't shorten: otherwise swaying also rocks the frame a little.
    domain.createCrossSection("beam", { a: 1e3, iy: 1e3, iz: 1, dyz: 0, h: 1, k: 1, j: 1 });
    domain.createCrossSection("column", { a: 1e3, iy: I, iz: I, dyz: 0, h: 0.1, k: 1, j: I });
    const [h, b, m] = [4, 6, 1000];
    domain.createNode(1, [0, 0, 0], FIXED);
    domain.createNode(2, [0, 0, -h], []);
    domain.createNode(3, [b, 0, -h], []);
    domain.createNode(4, [b, 0, 0], FIXED);
    domain.createBeam2D(1, [1, 2], 1, "column");
    domain.createBeam2D(2, [2, 3], 1, "beam");
    domain.createBeam2D(3, [3, 4], 1, "column");
    solver.loadCases[0].createNodalMass(2, m);
    solver.loadCases[0].createNodalMass(3, m);
    solver.solve();

    // Each column is fixed at both ends (the beam stops the top turning): 12EI / h^3.
    const sway = solver.modes[0];
    expectRelative(sway.omega ** 2, (24 * E * I) / (h ** 3 * 2 * m), 1e-6);
    const [u2] = domain.getNode(2).getModeDisplacements(sway, [DofID.Dx]);
    const [u3] = domain.getNode(3).getModeDisplacements(sway, [DofID.Dx]);
    expect(u3).toBeCloseTo(u2, 9);
  });

  test("on a pin-jointed truss: the joint's rotation drops out", () => {
    // Two bars at 45 degrees to the apex: K = EA / Lb in x and in z, so both modes have EA / (Lb m).
    const solver = model();
    const { domain } = solver;
    const m = 300;
    domain.createNode("l", [0, 0, 0], PIN);
    domain.createNode("top", [1, 0, -1], []);
    domain.createNode("r", [2, 0, 0], PIN);
    domain.createBeam2D(1, ["l", "top"], 1, 1, [true, true]);
    domain.createBeam2D(2, ["top", "r"], 1, 1, [true, true]);
    solver.loadCases[0].createNodalMass("top", m);
    solver.solve();

    expect(solver.modes).toHaveLength(2);
    for (const mode of solver.modes) expectRelative(mode.omega ** 2, (E * A) / (Math.SQRT2 * m));
    expect(domain.getNode("top").getModeDisplacements(solver.modes[0], [DofID.Ry])).toEqual([0]);
  });
});

describe("two masses", () => {
  test("on a cantilever: the eigenvalues of the flexibility matrix times the masses", () => {
    const solver = model();
    const { domain } = solver;
    const [a, m1, m2] = [2, 400, 100];
    domain.createNode(0, [0, 0, 0], FIXED);
    domain.createNode(1, [a, 0, 0], [DofID.Dx]);
    domain.createNode(2, [2 * a, 0, 0], [DofID.Dx]);
    domain.createBeam2D(1, [0, 1], 1, 1);
    domain.createBeam2D(2, [1, 2], 1, 1);
    solver.loadCases[0].createNodalMass(1, m1);
    solver.loadCases[0].createNodalMass(2, m2);
    solver.solve();

    // Deflections of a cantilever under unit loads: d11 = a^3/3EI, d12 = 5a^3/6EI, d22 = 8a^3/3EI.
    const f = a ** 3 / (E * I);
    const [d11, d12, d22] = [f / 3, (5 * f) / 6, (8 * f) / 3];
    // 1/omega^2 are the eigenvalues of D M = [[d11 m1, d12 m2], [d12 m1, d22 m2]].
    const tr = d11 * m1 + d22 * m2;
    const det = (d11 * d22 - d12 * d12) * m1 * m2;
    const root = Math.sqrt(tr * tr - 4 * det);

    expect(solver.modes).toHaveLength(2);
    expectRelative(solver.modes[0].omega ** 2, 2 / (tr + root));
    expectRelative(solver.modes[1].omega ** 2, 2 / (tr - root));

    // The first mode swings both masses the same way, the second against each other.
    const w = (mode: number, node: number) =>
      domain.getNode(node).getModeDisplacements(solver.modes[mode], [DofID.Dz])[0];
    expect(Math.sign(w(0, 1))).toBe(Math.sign(w(0, 2)));
    expect(Math.sign(w(1, 1))).toBe(-Math.sign(w(1, 2)));
    // M-orthogonal: m1 w1 w1' + m2 w2 w2' = 0.
    expect(m1 * w(0, 1) * w(1, 1) + m2 * w(0, 2) * w(1, 2)).toBeCloseTo(0, 12);
  });
});

describe("frames and edge cases", () => {
  test("turning the structure changes none of its frequencies", () => {
    const frequencies = (angle: number) => {
      const solver = model();
      const { domain } = solver;
      const at = (s: number): [number, number, number] => [s * Math.cos(angle), 0, s * Math.sin(angle)];
      domain.createNode(0, at(0), FIXED);
      for (let i = 1; i <= 4; i++) {
        domain.createNode(i, at(i), []);
        domain.createBeam2D(i, [i - 1, i], 1, 1);
        solver.loadCases[0].createNodalMass(i, 100 * i);
      }
      solver.solve();
      return solver.modes.map((m) => m.omega);
    };
    const flat = frequencies(0);
    expect(flat).toHaveLength(8);
    frequencies(Math.PI / 5).forEach((omega, i) => expectRelative(omega, flat[i], 1e-8));
  });

  test("a mass on a node with rotated axes: a roller across an inclined member", () => {
    const angle = Math.PI / 6;
    const solver = model();
    const { domain } = solver;
    domain.createNode("a", [0, 0, 0], FIXED);
    domain.createNode("b", [2 * Math.cos(angle), 0, 2 * Math.sin(angle)], [DofID.Dz]);
    domain.getNode("b").updateLcs({ locx: [Math.cos(angle), 0, Math.sin(angle)], locy: [0, 1, 0] });
    domain.createBeam2D(1, ["a", "b"], 1, 1);
    solver.loadCases[0].createNodalMass("b", 50);
    solver.solve();

    // Only stretching is left at b, along the member: EA / (l m).
    expect(solver.modes).toHaveLength(1);
    expectRelative(solver.modes[0].omega ** 2, (E * A) / (2 * 50));
  });

  test("a mass on a support, or no mass at all, gives no modes", () => {
    const solver = model();
    const { domain } = solver;
    domain.createNode(1, [0, 0, 0], FIXED);
    domain.createNode(2, [2, 0, 0], []);
    domain.createBeam2D(1, [1, 2], 1, 1);
    solver.solve();
    expect(solver.modes).toEqual([]);
    solver.loadCases[0].createNodalMass(1, 100);
    solver.solve();
    expect(solver.modes).toEqual([]);
  });

  test("masses on the same node add up", () => {
    const solver = model();
    const { domain } = solver;
    domain.createNode(1, [0, 0, 0], FIXED);
    domain.createNode(2, [2, 0, 0], [DofID.Dx]);
    domain.createBeam2D(1, [1, 2], 1, 1);
    solver.loadCases[0].createNodalMass(2, 30);
    solver.loadCases[0].createNodalMass(2, 70);
    solver.solve();
    expectRelative(solver.modes[0].omega ** 2, (3 * E * I) / (100 * 8));
  });

  test("a mass free to swing about a pin is a mechanism: omega 0, infinite period", () => {
    const solver = model();
    const { domain } = solver;
    domain.createNode("a", [0, 0, 0], PIN);
    domain.createNode("b", [2, 0, 0], []);
    domain.createBeam2D(1, ["a", "b"], 1, 1, [true, true]);
    solver.loadCases[0].createNodalMass("b", 10);
    solver.solve();
    const [mechanism, axial] = solver.modes;
    expect(mechanism.omega).toBeLessThan(1e-3);
    expect(mechanism.period).toBeGreaterThan(1e3);
    expectRelative(axial.omega ** 2, (E * A) / (2 * 10));
  });

  test("a mechanism where there is no mass is refused", () => {
    // A pin-jointed frame without a diagonal sways freely, and the mass sits elsewhere.
    const solver = model();
    const { domain } = solver;
    domain.createNode("a", [0, 0, 0], PIN);
    domain.createNode("b", [0, 0, -1], []);
    domain.createNode("c", [1, 0, -1], []);
    domain.createNode("d", [1, 0, 0], PIN);
    domain.createBeam2D(1, ["a", "b"], 1, 1, [true, true]);
    domain.createBeam2D(2, ["b", "c"], 1, 1, [true, true]);
    domain.createBeam2D(3, ["c", "d"], 1, 1, [true, true]);
    domain.createNode("e", [3, 0, 0], FIXED);
    domain.createNode("f", [4, 0, 0], []);
    domain.createBeam2D(4, ["e", "f"], 1, 1);
    solver.loadCases[0].createNodalMass("f", 10);
    expect(() => solver.solve()).toThrow(/mechanism/);
  });
});

describe("mode shapes", () => {
  test("between masses a member takes the shape a load at the mass would give it", () => {
    const solver = model();
    const { domain } = solver;
    const l = 4;
    domain.createNode(1, [0, 0, 0], FIXED);
    domain.createNode(2, [l, 0, 0], [DofID.Dx]);
    const beam = domain.createBeam2D(1, [1, 2], 1, 1) as Beam2D;
    solver.loadCases[0].createNodalMass(2, 100);
    solver.solve();

    const mode = solver.modes[0];
    const tip = domain.getNode(2).getModeDisplacements(mode, [DofID.Dz])[0];
    const { u, w } = beam.computeGlobalModeShape(mode, 8);
    // A cantilever under a tip load: w(x) = w_tip x^2 (3l - x) / 2l^3.
    w.forEach((wi, i) => {
      const x = (l * i) / 8;
      expect(wi).toBeCloseTo((tip * x * x * (3 * l - x)) / (2 * l ** 3), 12);
    });
    u.forEach((ui) => expect(ui).toBe(0));
  });

  test("at a hinge the member's own end rotation is recovered", () => {
    // Two cantilevers meet at the mass, the left one through a hinge: each holds it with 3EI / a^3.
    const solver = model();
    const { domain } = solver;
    const a = 2;
    domain.createNode(1, [0, 0, 0], FIXED);
    domain.createNode(2, [a, 0, 0], [DofID.Dx]);
    domain.createNode(3, [2 * a, 0, 0], FIXED);
    const left = domain.createBeam2D(1, [1, 2], 1, 1, [false, true]) as Beam2D;
    domain.createBeam2D(2, [2, 3], 1, 1);
    solver.loadCases[0].createNodalMass(2, 100);
    solver.solve();

    const mode = solver.modes[0];
    expectRelative(mode.omega ** 2, (6 * E * I) / (a ** 3 * 100));
    // The left member is a cantilever pushed at its tip: its end turns by 3w / 2a (phi = -w').
    const ends = left.computeModeEndDisplacement(mode);
    expect(ends[5]).toBeCloseTo((-3 * ends[4]) / (2 * a), 12);
  });
});

describe("mass along members", () => {
  const MU = 78.5; // kg/m: 0.01 m2 of steel
  const BENDING = Math.sqrt((E * I) / MU);

  /** A straight beam along x of n equal members, all carrying MU, held in x so only bending is left. */
  function beam(n: number, start: DofID[], end: DofID[], hingeAt?: number): ModalSolver {
    const solver = model();
    const { domain } = solver;
    const l = 10;
    for (let i = 0; i <= n; i++)
      domain.createNode(i, [(l * i) / n, 0, 0], i === 0 ? start : i === n ? end : [DofID.Dx]);
    for (let i = 0; i < n; i++) {
      domain.createBeam2D(i, [i, i + 1], 1, 1, [false, i === hingeAt]);
      solver.loadCases[0].createBeamMass(i, MU);
    }
    solver.solve();
    return solver;
  }

  test("a slender member's mass matrix is the classic mu l / 420 one", () => {
    const solver = model();
    const { domain } = solver;
    domain.createNode(1, [0, 0, 0], []);
    domain.createNode(2, [3, 0, 4], []);
    const member = domain.createBeam2D(1, [1, 2], 1, 1) as Beam2D;
    const l = 5;
    // Rotations are phi = -w', which flips the coupling terms' signs against the usual table.
    const classic = [
      [140, 0, 0, 70, 0, 0],
      [0, 156, -22 * l, 0, 54, 13 * l],
      [0, -22 * l, 4 * l * l, 0, -13 * l, -3 * l * l],
      [70, 0, 0, 140, 0, 0],
      [0, 54, -13 * l, 0, 156, 22 * l],
      [0, 13 * l, -3 * l * l, 0, 22 * l, 4 * l * l],
    ];
    const local = member.computeLocalMassMatrix(MU);
    classic.forEach((row, i) => row.forEach((x, j) => expect(local.get([i, j])).toBeCloseTo((MU * l * x) / 420, 6)));

    // Moved as a rigid body in global x or z, the turned member carries its whole mass.
    const m = member.computeMassMatrix(MU);
    for (const u of [
      [1, 0, 0, 1, 0, 0],
      [0, 1, 0, 0, 1, 0],
    ]) {
      expect(math.dot(u, math.multiply(m, u) as math.Matrix)).toBeCloseTo(MU * l, 8);
    }

    // Hinged at both ends, it is a bar turning rigidly: mu l / 6 [2 1; 1 2] across it.
    member.hinges = [true, true];
    const hinged = member.computeLocalMassMatrix(MU);
    expect(hinged.get([1, 1])).toBeCloseTo((MU * l) / 3, 8);
    expect(hinged.get([1, 4])).toBeCloseTo((MU * l) / 6, 8);
    for (let j = 0; j < 6; j++) expect(hinged.get([2, j])).toBe(0);
  });

  test("one member stretching by hand: M = mu L / 3, omega^2 = 3EA / mu L^2", () => {
    const solver = model();
    const { domain } = solver;
    domain.createNode(1, [0, 0, 0], FIXED);
    domain.createNode(2, [2, 0, 0], [DofID.Dz, DofID.Ry]);
    domain.createBeam2D(1, [1, 2], 1, 1);
    solver.loadCases[0].createBeamMass(1, MU);
    solver.solve();
    expect(solver.modes).toHaveLength(1);
    expectRelative(solver.modes[0].omega ** 2, (3 * E * A) / (MU * 4));
  });

  test("a simply supported beam: omega = (n pi / L)^2 sqrt(EI / mu)", () => {
    const solver = beam(20, PIN, PIN);
    [1, 2, 3].forEach((n, i) => expectRelative(solver.modes[i].omega, ((n * Math.PI) / 10) ** 2 * BENDING, 1e-4));
  });

  test("a cantilever: beta L = 1.875104, 4.694091, 7.854757", () => {
    const solver = beam(20, FIXED, [DofID.Dx]);
    [1.875104069, 4.694091133, 7.854757438].forEach((bl, i) =>
      expectRelative(solver.modes[i].omega, (bl / 10) ** 2 * BENDING, 3e-5)
    );
  });

  test("the error falls as h^4 and stays above the exact value", () => {
    const exact = (1.875104069 / 10) ** 2 * BENDING;
    const error = (n: number) => (beam(n, FIXED, [DofID.Dx]).modes[0].omega - exact) / exact;
    const [coarse, fine] = [error(4), error(8)];
    expect(fine).toBeGreaterThan(0);
    expect(coarse / fine).toBeGreaterThan(14);
    expect(coarse / fine).toBeLessThan(17);
  });

  test("a hinge at midspan of a fixed-fixed beam: each half swings as a cantilever, then fixed-pinned", () => {
    const solver = beam(20, FIXED, FIXED, 9);
    expectRelative(solver.modes[0].omega, (1.875104069 / 5) ** 2 * BENDING, 3e-5);
    expectRelative(solver.modes[1].omega, (3.926602312 / 5) ** 2 * BENDING, 3e-5);
  });

  test("a point mass and the member's own mass together", () => {
    // Rayleigh's classic: a cantilever's own mass adds 33/140 of itself at the tip, nearly exactly.
    const solver = model();
    const { domain } = solver;
    const [l, tip] = [3, 1000];
    domain.createNode(1, [0, 0, 0], FIXED);
    domain.createNode(2, [l, 0, 0], [DofID.Dx]);
    domain.createBeam2D(1, [1, 2], 1, 1);
    solver.loadCases[0].createNodalMass(2, tip);
    solver.loadCases[0].createBeamMass(1, MU);
    solver.solve();
    expectRelative(solver.modes[0].omega ** 2, (3 * E * I) / (l ** 3 * (tip + (33 / 140) * MU * l)), 1e-4);
  });
});
