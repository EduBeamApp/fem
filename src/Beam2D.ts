import * as math from "mathjs";
import { condensation } from "./condensation";
import { Domain } from "./Domain";
import { LoadCase } from "./LoadCase";
import { DofID, LabelType } from ".";
import { Element } from "./Element";
import type { Mode } from "./ModalSolver";

/** 4-point Gauss-Legendre points and weights on [0, 1], as [xi, weight]. */
const GAUSS_4: readonly (readonly [number, number])[] = (() => {
  const a = Math.sqrt(3 / 7 - (2 / 7) * Math.sqrt(6 / 5));
  const b = Math.sqrt(3 / 7 + (2 / 7) * Math.sqrt(6 / 5));
  const wa = (18 + Math.sqrt(30)) / 36;
  const wb = (18 - Math.sqrt(30)) / 36;
  return [
    [(1 - b) / 2, wb / 2],
    [(1 - a) / 2, wa / 2],
    [(1 + a) / 2, wa / 2],
    [(1 + b) / 2, wb / 2],
  ];
})();

/**
 * Implementation of Timoshenko beam element in 2D (xz plane)
 */
export class Beam2D extends Element {
  hinges: [boolean, boolean]; // indicates element hinges

  /**
   * Constructor
   * @param label element label (num)
   * @param nodes element nodes
   * @param mat element material (num)
   * @param cs element cross section (num)
   * @param hinges array of two boolean values indicating if hinge is present at start or end
   */
  constructor(
    label: LabelType,
    domain: Domain,
    nodes: Array<LabelType>,
    mat: LabelType,
    cs: LabelType,
    hinges: [boolean, boolean] = [false, false]
  ) {
    super(label, domain, nodes, mat, cs);
    this.hinges = hinges;
  }

  getNodeDofs(node: LabelType): Array<DofID> {
    return [DofID.Dx, DofID.Dz, DofID.Ry];
  }

  getLocationArray() {
    let loc = Array<number>();
    for (const n of this.nodes) {
      //console.log("Element ", this.label, "Node ", n, "loc:", solver.getNodeLocationArray(n, [DofID.Dx, DofID.Dz, DofID.Ry]));
      loc = loc.concat(this.domain.solver.getNodeLocationArray(n, [DofID.Dx, DofID.Dz, DofID.Ry]));
    }
    return loc;
  }
  // evaluates l, dx, dz
  /**
   * Returns Beam2D geometry object containing l: length, dx: element projection in to x axis, dz: element projection in z axis
   */
  computeGeo() {
    const c1: Array<number> = this.domain.getNode(this.nodes[0]).coords;
    const c2: Array<number> = this.domain.getNode(this.nodes[1]).coords;
    const dx: number = c2[0] - c1[0];
    const dz: number = c2[2] - c1[2];
    const l: number = Math.sqrt(dx * dx + dz * dz);
    return { l: l, dx: dx, dz: dz };
  }
  /**
   * Returns tru if element has start or end hinge (or both)
   */
  hasHinges() {
    return this.hinges[0] || this.hinges[1];
  }
  /**
   * Computes element transformation matrix from local to global (nodal) c.s.
   */
  computeT(): math.Matrix {
    const geo = this.computeGeo();
    const c: number = geo.dx / geo.l;
    const s: number = geo.dz / geo.l;
    let t = math.matrix([
      [c, s, 0, 0, 0, 0],
      [-s, c, 0, 0, 0, 0],
      [0, 0, 1, 0, 0, 0],
      [0, 0, 0, c, s, 0],
      [0, 0, 0, -s, c, 0],
      [0, 0, 0, 0, 0, 1],
    ]); // rl = t*rg;

    if (this.domain.getNode(this.nodes[0]).hasLcs() || this.domain.getNode(this.nodes[1]).hasLcs()) {
      let T_n2g = math.zeros(6); // rg = T_n2g rn
      T_n2g = math.subset(
        T_n2g,
        math.index([0, 1, 2], [0, 1, 2]),
        this.domain.getNode(this.nodes[0]).getTransformationMtrx(this.getNodeDofs(this.nodes[0]))
      );
      T_n2g = math.subset(
        T_n2g,
        math.index([3, 4, 5], [3, 4, 5]),
        this.domain.getNode(this.nodes[1]).getTransformationMtrx(this.getNodeDofs(this.nodes[1]))
      );
      t = math.multiply(t, T_n2g);
    }
    return t;
  }
  /**
   * The share of shear in the member's bending flexibility, Phi = 12 EI / (k G A l^2): zero for a
   * member that does not deform in shear (Euler-Bernoulli), and growing as it gets short and deep.
   * The stiffness, the loads' fixed-end forces and the deflected shape all depend on it.
   */
  computeShearFactor(): number {
    const mat = this.getMaterial();
    const cs = this.getCS();
    const l = this.computeGeo().l;
    return (12 * mat.e * cs.iy) / (cs.k * mat.g * cs.a * l * l);
  }

  /**
   * The deflection across the member at xi (0 to 1 along it) from unit end displacements
   * [w1, phi1, w2, phi2]: the exact Timoshenko shapes, which are the classic cubic ones when the
   * member does not deform in shear. Rotations are phi = -w' in that case.
   */
  computeEndShapes(xi: number): [number, number, number, number] {
    const l = this.computeGeo().l;
    const phi = this.computeShearFactor();
    const d = 1 + phi;
    return [
      ((1 - xi) * (phi + 1 + xi - 2 * xi * xi)) / d,
      (l * xi * (xi - 1) * (phi + 2 - 2 * xi)) / (2 * d),
      (xi * (phi + 3 * xi - 2 * xi * xi)) / d,
      (-l * xi * (xi - 1) * (phi + 2 * xi)) / (2 * d),
    ];
  }

  /**
   * Computes Beam2D local stifness matrix
   * @param retCondenseSubMats when true, extended info on condensed DOFs is provided
   */
  computeLocalStiffnessMtrx(retCondenseSubMats: boolean = false) {
    const geo = this.computeGeo();
    const mat = this.getMaterial();
    const cs = this.getCS();

    const ea = mat.e * cs.a;
    const eiy = mat.e * cs.iy;
    const l = geo.l;
    const l2 = l * l;
    const l3 = l2 * l;
    const fi = this.computeShearFactor();
    const fi1 = 1 + fi;
    const answer = math.matrix([
      [ea / l, 0, 0, -ea / l, 0, 0],
      [0, (12 * eiy) / l3 / fi1, (-6 * eiy) / l2 / fi1, 0, (-12 * eiy) / l3 / fi1, (-6 * eiy) / l2 / fi1],
      [0, (-6 * eiy) / l2 / fi1, ((4 + fi) * eiy) / l / fi1, 0, (6 * eiy) / l2 / fi1, ((2 - fi) * eiy) / l / fi1],
      [-ea / l, 0, 0, ea / l, 0, 0],
      [0, (-12 * eiy) / l3 / fi1, (6 * eiy) / l2 / fi1, 0, (12 * eiy) / l3 / fi1, (6 * eiy) / l2 / fi1],
      [0, (-6 * eiy) / l2 / fi1, ((2 - fi) * eiy) / l / fi1, 0, (6 * eiy) / l2 / fi1, ((4 + fi) * eiy) / l / fi1],
    ]);

    // static condensation if some ends are hinges
    // a=nonzero force value, b=zero force(moment) value
    if (this.hasHinges()) {
      let a: number[];
      let b: number[];
      if (this.hinges[0] && this.hinges[1]) {
        a = [0, 1, 3, 4];
        b = [2, 5];
      } else if (this.hinges[0]) {
        a = [0, 1, 3, 4, 5];
        b = [2];
      } else if (this.hinges[1]) {
        a = [0, 1, 2, 3, 4];
        b = [5];
      } else {
        throw new Error("hasHinges() said there is a hinge");
      }
      const kaa = answer.subset(math.index(a, a));
      const kab = answer.subset(math.index(a, b));
      const kbb = answer.subset(math.index(b, b));
      const k2 = math.subtract(kaa, math.multiply(math.multiply(kab, math.inv(kbb)), math.transpose(kab)));

      let answer2 = math.zeros(6, 6);
      answer2 = math.subset(answer2, math.index(a, a), k2);

      if (retCondenseSubMats) {
        return {
          answer: answer2,
          a: a,
          b: b,
          kaa: kaa,
          kab: kab,
          kbb: kbb,
        };
      } else {
        return { answer: answer2 };
      }
    }
    return { answer: answer };
  }
  /**
   * Computes local initial stress matrix
   * @param N normal force
   */
  computeLocalInitialStressMtrx(N: number) {
    const geo = this.computeGeo();
    const mat = this.getMaterial();
    const cs = this.getCS();
    const l: number = geo.l;
    const l2: number = l * l;
    const c: number = N / l;

    const fi = (12 * mat.e * cs.iy) / (cs.k * mat.g * cs.a * l * l);
    const fi2 = fi * fi;
    const answer = math.matrix([
      [0, 0, 0, 0, 0, 0],
      [0, 6 / 5 + 2 * fi + fi2, -l / 10, 0, -6 / 5 - 2 * fi - fi2, -l / 10],
      [
        0,
        -l / 10,
        (2 * l2) / 15 + (l2 * fi) / 6 + (l2 * fi2) / 12,
        0,
        l / 10,
        -l2 / 30 - (l2 * fi) / 6 - (l2 * fi2) / 12,
      ],
      [0, 0, 0, 0, 0, 0],
      [0, -6 / 5 - 2 * fi - fi2, l / 10, 0, 6 / 5 + 2 * fi + fi2, l / 10],
      [
        0,
        -l / 10,
        -l2 / 30 - (l2 * fi) / 6 - (l2 * fi2) / 12,
        0,
        l / 10,
        (2 * l2) / 15 + (l2 * fi) / 6 + (l2 * fi2) / 12,
      ],
    ]);
    math.multiply(answer, c / (1 + fi) / (1 + fi));

    // KNOWN BUG, kept as it is: `answer` is a mathjs Matrix, which can't be indexed like an array, so
    // answer[1] is undefined and this throws. The cast only states what the code does today.
    const raw = answer as unknown as number[][];
    const cc = Math.min(Math.abs(raw[1][1]), Math.abs(raw[2][2])) / 1000.0;
    raw[0][0] = cc;
    raw[0][3] = -cc;
    raw[3][0] = -cc;
    raw[3][3] = cc;

    // static condensation if some ends are hinges
    // a=nonzero force value, b=zero force(moment) value
    if (this.hasHinges()) {
      const stiffrec = condensation(this.computeLocalStiffnessMtrx(true));
      const asize: number = (math.size(stiffrec.a) as number[])[0];
      const t = math.zeros(6, asize);

      math.subset(t, math.index(stiffrec.a, math.range(0, asize)), math.identity(asize));
      //print "t:",t``
      //print (-1)*dot(linalg.inv(kbb),kab.transpose())
      //print "ti",t[ix_(b),:]
      math.subset(
        t,
        math.index(stiffrec.b, math.range(0, asize)),
        math.multiply(math.multiply(math.inv(stiffrec.kbb), math.transpose(stiffrec.kab)), -1.0)
      );
      //print "t:",t
      const k2 = math.multiply(math.transpose(t), math.multiply(answer, t));
      const answer2 = math.zeros(6, 6);
      math.subset(stiffrec.a, math.index(stiffrec.a, stiffrec.a), k2);
      return answer2;
      //print answer
    }
    return answer;
  }

  /**
   * Local mass matrix, from the translational inertia rho*A only (rotary inertia is left out, as is
   * usual for frames). The consistent one integrates the member's own displacement shapes, so it
   * follows the stiffness: the classic 156/22/54/13 matrix for a slender member, the Timoshenko
   * shapes for a deep one, and at a hinge the shape the stiffness condensed the end rotation into.
   * @param lumped half the mass at each end, plus a small rotational inertia (rho*A*l^3/78)
   */
  computeLocalMassMatrix(lumped = false): math.Matrix {
    const l = this.computeGeo().l;
    const mass = this.getMaterial().d * this.getCS().a * l;

    if (lumped) {
      const r = (mass * l * l) / 78;
      // A hinged end's rotation is not the node's: the member puts no rotational inertia on it.
      const diagonal = [mass / 2, mass / 2, this.hinges[0] ? 0 : r, mass / 2, mass / 2, this.hinges[1] ? 0 : r];
      return math.diag(diagonal) as math.Matrix;
    }

    // Products of the cubic shapes are of degree 6, which 4-point Gauss integrates exactly.
    const m = Array.from({ length: 6 }, () => Array.from({ length: 6 }, () => 0));
    for (const [xi, weight] of GAUSS_4) {
      const [n1, n2, n3, n4] = this.computeEndShapes(xi);
      const nu = [1 - xi, 0, 0, xi, 0, 0];
      const nw = [0, n1, n2, 0, n3, n4];
      for (let i = 0; i < 6; i++) {
        for (let j = 0; j < 6; j++) m[i][j] += weight * mass * (nu[i] * nu[j] + nw[i] * nw[j]);
      }
    }
    const answer = math.matrix(m);
    if (!this.hasHinges()) return answer;

    // r_b = -kbb^-1 kab^T r_a, so r = t r_a and the condensed mass is t^T M t.
    const { a, b, kab, kbb } = condensation(this.computeLocalStiffnessMtrx(true));
    let t = math.zeros(6, a.length) as math.Matrix;
    t = math.subset(t, math.index(a, math.range(0, a.length)), math.identity(a.length));
    t = math.subset(
      t,
      math.index(b, math.range(0, a.length)),
      math.multiply(math.multiply(math.inv(kbb), math.transpose(kab)), -1)
    );
    const condensed = math.multiply(math.multiply(math.transpose(t), answer), t);
    return math.subset(math.zeros(6, 6) as math.Matrix, math.index(a, a), condensed);
  }

  /**
   * Evaluate element stiffness matrix in global c.s.
   */
  computeStiffness() {
    const kl = this.computeLocalStiffnessMtrx();
    const t = this.computeT();
    const k = math.multiply(math.multiply(math.transpose(t), kl.answer), t);
    return k;
  }

  /**
   * Mass matrix in global axes.
   * @param lumped see computeLocalMassMatrix
   */
  computeMassMatrix(lumped = false): math.Matrix {
    const t = this.computeT();
    return math.multiply(math.multiply(math.transpose(t), this.computeLocalMassMatrix(lumped)), t);
  }

  /**
   * Evaluates initial stress matrix in global c.s.
   * @param N Element normal force
   */
  computeInitialStressMatrix(N: number) {
    const kl = this.computeLocalInitialStressMtrx(N);
    const t = this.computeT();
    const k = math.multiply(math.multiply(math.transpose(t), kl), t);
    return k;
  }

  /**
   * Computes element end displacement vector (in element local c.s.)
   * @param r global vector of unknowns
   */
  computeEndDisplacement(lc: LoadCase) {
    const t = this.computeT();
    const loc = this.getLocationArray();
    let rloc = math.multiply(t, math.subset(lc.r, math.index(loc)));

    if (this.hasHinges()) {
      const stiffrec = condensation(this.computeLocalStiffnessMtrx(true));
      let bl = math.zeros(6);
      for (const load of lc.getElementLoadsOnElement(this.label)) {
        bl = math.add(bl, load.getLoadVectorForClampedBeam()) as number[];
      }
      if (this.hasHinges()) {
        // re[ix_(b)] = dot(linalg.inv(kbb), -bl[ix_(b)] - dot(kab.transpose(), re[ix_(a)] ) )

        rloc = math.subset(
          rloc,
          math.index(stiffrec.b),
          math.multiply(
            math.inv(stiffrec.kbb),
            math.multiply(
              math.add(
                math.subset(bl, math.index(stiffrec.b)),
                math.squeeze(math.multiply(math.transpose(stiffrec.kab), math.subset(rloc, math.index(stiffrec.a))))
              ),
              -1.0
            )
          )
        );
      }
    }
    return rloc;
  }

  /**
   * Computes element end forces (in element local c.s.)
   * @param lc load case reference
   */
  computeEndForces(lc: LoadCase) {
    const t = this.computeT();
    const loc = this.getLocationArray();
    const re = math.multiply(t, math.subset(lc.r, math.index(loc)));

    const stiffrec = this.computeLocalStiffnessMtrx(true);
    let fe = math.multiply(stiffrec.answer, re) as math.Matrix;

    let bl = math.zeros(6) as math.Matrix;
    for (const load of lc.getElementLoadsOnElement(this.label)) {
      bl = math.add(bl, load.getLoadVectorForClampedBeam()) as math.Matrix;
    }

    if (this.hasHinges()) {
      const c = condensation(stiffrec);
      // fe[ix_(a)] += bl[ix_(a)] - dot(dot(kab,linalg.inv(kbb)),bl[ix_(b)])

      const h1 = math.multiply(c.kab, math.inv(c.kbb));

      if (c.b.length == 1) {
        const blv = bl.get(c.b);
        for (let i = 0; i < c.a.length; i++) {
          fe.set([c.a[i]], fe.get([c.a[i]]) + bl.get([c.a[i]]) - h1.get([i, 0]) * blv);
        }
      } else {
        const help = math.subtract(
          math.subset(bl, math.index(c.a)),
          math.multiply(h1, math.subset(bl, math.index(c.b)))
        );

        fe = math.add(fe, math.subset(fe, math.index(c.a), help));
        //fe = math.subset(fe, math.index(c.a), fe);
      }
    } else {
      fe = math.add(fe, bl) as math.Matrix;
    }
    return fe;
  }

  /**
   * Computes nseg+1 values of local deflections
   * @param lc reference to load case
   * @param nseg deflection will be evaluated in nseg+1 points generated along the element
   */
  computeLocalDefl(lc: LoadCase, nseg: number) {
    const rl = this.computeEndDisplacement(lc);
    const u: number[] = [];
    const w: number[] = [];

    const eloads = lc.getElementLoadsOnElement(this.label);
    for (let iseg = 0; iseg <= nseg; iseg++) {
      const xl = iseg / nseg; // [0,1]
      // components from end displacements
      const n = this.computeEndShapes(xl);
      let wl = n[0] * rl.get([1]) + n[1] * rl.get([2]) + n[2] * rl.get([4]) + n[3] * rl.get([5]);
      let ul = (1 - xl) * rl.get([0]) + xl * rl.get([3]);
      // add contributions of loads
      for (const load of eloads) {
        const c = load.computeBeamDeflectionContrib(xl);
        wl += c.w;
        ul += c.u;
      }
      u.push(ul);
      w.push(wl);
    }
    return { u: u, w: w };
  }

  /**
   * Computes nseg+1 values of global deflections
   * @param lc reference to load case
   * @param nseg deflection will be evaluated in nseg+1 points generated along the element
   */
  computeGlobalDefl(lc: LoadCase, nseg: number) {
    const ld = this.computeLocalDefl(lc, nseg);
    const geo = this.computeGeo();
    const c: number = geo.dx / geo.l;
    const s: number = geo.dz / geo.l;
    const ug = [];
    const wg = [];
    for (let i = 0; i <= nseg; i++) {
      ug.push(ld.u[i] * c - ld.w[i] * s);
      wg.push(ld.w[i] * c + ld.u[i] * s);
    }
    return { u: ug, w: wg };
  }

  /**
   * End displacements in the member's local axes for a vibration mode. Rotations at hinges are
   * recovered as the stiffness condensed them; no member loads act in a mode.
   */
  computeModeEndDisplacement(mode: Mode): number[] {
    const loc = this.getLocationArray();
    const rg = loc.map((code) => mode.shape[code]);
    const rl = (math.multiply(this.computeT(), rg) as math.Matrix).toArray() as number[];
    if (!this.hasHinges()) return rl;

    const { a, b, kab, kbb } = condensation(this.computeLocalStiffnessMtrx(true));
    const ra = a.map((i) => rl[i]);
    const rb = math.multiply(math.multiply(math.inv(kbb), math.transpose(kab)), ra) as math.Matrix;
    b.forEach((i, j) => (rl[i] = -(rb.get([j]) as number)));
    return rl;
  }

  /**
   * A vibration mode's shape along the member, in global axes, at nseg+1 points from its first node.
   * @param mode a mode from ModalSolver
   * @param nseg number of segments
   */
  computeGlobalModeShape(mode: Mode, nseg: number): { u: number[]; w: number[] } {
    const rl = this.computeModeEndDisplacement(mode);
    const { l, dx, dz } = this.computeGeo();
    const c = dx / l;
    const s = dz / l;
    const u: number[] = [];
    const w: number[] = [];
    for (let iseg = 0; iseg <= nseg; iseg++) {
      const xi = iseg / nseg;
      const n = this.computeEndShapes(xi);
      const wl = n[0] * rl[1] + n[1] * rl[2] + n[2] * rl[4] + n[3] * rl[5];
      const ul = (1 - xi) * rl[0] + xi * rl[3];
      u.push(ul * c - wl * s);
      w.push(wl * c + ul * s);
    }
    return { u, w };
  }

  /**
   * Computes the values of normal force along element
   * @param lc load case reference
   * @param nseg number of points-1
   */
  computeNormalForce(lc: LoadCase, nseg: number) {
    //Computes >=nseg+1 values of local normal force,
    //returns list of distances, values N(x) and where labels should be  plotted
    const F = this.computeEndForces(lc);
    const geo = this.computeGeo();
    const x = [];
    const N = [];

    const eloads = lc.getElementLoadsOnElement(this.label);
    for (let iseg = 0; iseg <= nseg; iseg++) {
      const xi = (geo.l * iseg) / nseg;
      let Ni = -F.get([0]);
      // add contributions of loads
      for (const load of eloads) {
        Ni += load.computeBeamNContrib(xi);
      }
      x.push(xi);
      N.push(Ni);
    }
    return { x: x, N: N };
  }

  computeNormalForceAt(lc: LoadCase, xi: number) {
    const F = this.computeEndForces(lc);

    const eloads = lc.getElementLoadsOnElement(this.label);
    let Ni = -F.get([0]);

    // add contributions of loads
    for (const load of eloads) {
      Ni += load.computeBeamNContrib(xi);
    }

    return Ni;
  }

  /**
   * Computes the values of shear force along element
   * @param lc load case reference
   * @param nseg number of points-1
   */
  computeShearForce(lc: LoadCase, nseg: number) {
    //Computes >=nseg+1 values of local normal force,
    //returns list of distances, values N(x) and where labels should be  plotted
    const F = this.computeEndForces(lc);
    const geo = this.computeGeo();
    const x = [];
    const V = [];

    const eloads = lc.getElementLoadsOnElement(this.label);
    for (let iseg = 0; iseg <= nseg; iseg++) {
      const xi = (geo.l * iseg) / nseg;
      let Vi = -F.get([1]);
      // add contributions of loads
      for (const load of eloads) {
        Vi += load.computeBeamVContrib(xi);
      }
      x.push(xi);
      V.push(Vi);
    }
    return { x: x, V: V };
  }

  computeShearForceAt(lc: LoadCase, xi: number) {
    const F = this.computeEndForces(lc);

    const eloads = lc.getElementLoadsOnElement(this.label);
    let Vi = -F.get([1]);

    // add contributions of loads
    for (const load of eloads) {
      Vi += load.computeBeamVContrib(xi);
    }

    return Vi;
  }

  /**
   * Computes the values of bending moment along element
   * @param lc load case reference
   * @param nseg number of points-1
   */
  computeBendingMoment(lc: LoadCase, nseg: number) {
    //Computes >=nseg+1 values of local bending moment,
    //returns list of distances, values N(x) and where labels should be  plotted
    const F = this.computeEndForces(lc);
    const geo = this.computeGeo();
    const x = [];
    const M = [];

    const eloads = lc.getElementLoadsOnElement(this.label);
    for (let iseg = 0; iseg <= nseg; iseg++) {
      const xi = (geo.l * iseg) / nseg;
      let Mi = -F.get([2]) - F.get([1]) * xi;
      // add contributions of loads
      for (const load of eloads) {
        Mi += load.computeBeamMContrib(xi);
      }
      x.push(xi);
      M.push(Mi);
    }
    return { x: x, M: M };
  }

  computeBendingMomentAt(lc: LoadCase, xi: number) {
    const F = this.computeEndForces(lc);

    const eloads = lc.getElementLoadsOnElement(this.label);
    let Mi = -F.get([2]) - F.get([1]) * xi;

    // add contributions of loads
    for (const load of eloads) {
      Mi += load.computeBeamMContrib(xi);
    }

    return Mi;
  }
}
