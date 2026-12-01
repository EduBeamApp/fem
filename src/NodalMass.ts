import { Domain } from "./Domain";
import { Load } from "./Load";
import { DofID, LabelType } from ".";

/**
 * A point mass at a node [kg], for ModalSolver. It moves with the node in x and z alike; its
 * rotational inertia is left out, as for a particle.
 */
export class NodalMass extends Load {
  mass: number;

  constructor(node: LabelType, domain: Domain, mass: number) {
    super(node, domain);
    this.mass = mass;
  }

  change(node: LabelType, mass: number) {
    this.target = node.toString();
    this.mass = mass;
  }

  /**
   * Code numbers of the node's translations, which the mass sits on. A mass is the same in every
   * direction, so a node's rotated axes don't change it.
   */
  /** Its mass matrix over getLocationArray: m on each translation. */
  computeMassMatrix(): number[][] {
    const n = this.getLocationArray().length;
    return Array.from({ length: n }, (_row, i) => Array.from({ length: n }, (_col, j) => (i === j ? this.mass : 0)));
  }

  getLocationArray(): number[] {
    const dofs = this.domain.solver.getNodeDofIDs(this.target).filter((d) => d === DofID.Dx || d === DofID.Dz);
    return this.domain.solver.getNodeLocationArray(this.target, dofs);
  }
}
