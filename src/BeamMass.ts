import { Domain } from "./Domain";
import { Load } from "./Load";
import { LabelType } from ".";
import type { Beam2D } from "./Beam2D";

/**
 * A mass spread evenly along a member [kg/m], for ModalSolver: the member's own weight, or what it
 * carries. It moves with the member across and along it.
 */
export class BeamMass extends Load {
  /** [kg/m] */
  mass: number;

  constructor(element: LabelType, domain: Domain, mass: number) {
    super(element, domain);
    this.mass = mass;
  }

  change(element: LabelType, mass: number) {
    this.target = element.toString();
    this.mass = mass;
  }

  /** The member's mass matrix in global axes. */
  computeMassMatrix(): number[][] {
    const beam = this.domain.getElement(this.target) as Beam2D;
    return beam.computeMassMatrix(this.mass).toArray() as number[][];
  }

  getLocationArray(): number[] {
    return this.domain.getElement(this.target).getLocationArray();
  }
}
