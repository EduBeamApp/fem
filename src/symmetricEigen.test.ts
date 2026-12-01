import { describe, expect, test } from "vitest";
import { generalizedSymmetricEigen, symmetricEigen } from "./symmetricEigen";

/** A reproducible pseudo-random number in [-1, 1). */
function random(seed: number): () => number {
  let s = seed;
  return () => {
    s = (s * 1103515245 + 12345) % 2147483648;
    return (s / 2147483648) * 2 - 1;
  };
}

function randomSymmetric(n: number, seed: number): number[][] {
  const r = random(seed);
  const a = Array.from({ length: n }, () => Array.from({ length: n }, () => 0));
  for (let i = 0; i < n; i++) {
    for (let j = 0; j <= i; j++) a[i][j] = a[j][i] = r();
  }
  return a;
}

/** A symmetric positive definite matrix: B B^T + n I. */
function randomSpd(n: number, seed: number): number[][] {
  const b = randomSymmetric(n, seed);
  return b.map((row, i) => row.map((_, j) => b[i].reduce((s, x, k) => s + x * b[j][k], 0) + (i === j ? n : 0)));
}

const times = (a: number[][], x: number[]) => a.map((row) => row.reduce((s, v, j) => s + v * x[j], 0));
const dot = (x: number[], y: number[]) => x.reduce((s, v, i) => s + v * y[i], 0);

describe("symmetricEigen", () => {
  test("an empty and a 1x1 matrix", () => {
    expect(symmetricEigen([])).toEqual({ values: [], vectors: [] });
    expect(symmetricEigen([[3]])).toEqual({ values: [3], vectors: [[1]] });
  });

  test("a 2x2 matrix by hand: [[2, 1], [1, 2]] has 1 and 3", () => {
    const { values, vectors } = symmetricEigen([
      [2, 1],
      [1, 2],
    ]);
    expect(values[0]).toBeCloseTo(1, 14);
    expect(values[1]).toBeCloseTo(3, 14);
    expect(Math.abs(vectors[0][0])).toBeCloseTo(Math.SQRT1_2, 14);
    expect(vectors[0][0] * vectors[0][1]).toBeCloseTo(-0.5, 14);
  });

  test("repeated eigenvalues still give an orthonormal basis", () => {
    const a = [
      [2, 0, 0],
      [0, 2, 0],
      [0, 0, 5],
    ];
    const { values, vectors } = symmetricEigen(a);
    expect(values).toEqual([2, 2, 5]);
    for (let i = 0; i < 3; i++) {
      for (let j = 0; j < 3; j++) expect(dot(vectors[i], vectors[j])).toBeCloseTo(i === j ? 1 : 0, 14);
    }
  });

  test.each([5, 40, 120])("a random %i x %i matrix: A v = lambda v, orthonormal, ascending", (n) => {
    const a = randomSymmetric(n, n);
    const { values, vectors } = symmetricEigen(a);
    expect(values).toHaveLength(n);
    for (let i = 1; i < n; i++) expect(values[i]).toBeGreaterThanOrEqual(values[i - 1]);
    // The trace is the sum of the eigenvalues.
    expect(values.reduce((s, x) => s + x, 0)).toBeCloseTo(
      a.reduce((s, row, i) => s + row[i], 0),
      10
    );
    for (let i = 0; i < n; i++) {
      const av = times(a, vectors[i]);
      av.forEach((x, k) => expect(x).toBeCloseTo(values[i] * vectors[i][k], 10));
      for (let j = i; j < n; j++) expect(dot(vectors[i], vectors[j])).toBeCloseTo(i === j ? 1 : 0, 12);
    }
  });
});

describe("generalizedSymmetricEigen", () => {
  test("K x = lambda M x, with M-orthonormal vectors", () => {
    const n = 30;
    const k = randomSymmetric(n, 7);
    const m = randomSpd(n, 11);
    const { values, vectors } = generalizedSymmetricEigen(k, m);
    for (let i = 0; i < n; i++) {
      const kx = times(k, vectors[i]);
      const mx = times(m, vectors[i]);
      kx.forEach((x, r) => expect(x).toBeCloseTo(values[i] * mx[r], 9));
      for (let j = i; j < n; j++) expect(dot(vectors[j], mx)).toBeCloseTo(i === j ? 1 : 0, 12);
    }
  });

  test("a singular M is refused", () => {
    expect(() =>
      generalizedSymmetricEigen(
        [
          [1, 0],
          [0, 1],
        ],
        [
          [1, 1],
          [1, 1],
        ]
      )
    ).toThrow(RangeError);
  });
});
