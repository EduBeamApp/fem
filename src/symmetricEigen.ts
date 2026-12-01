/**
 * Dense eigenproblems for the small symmetric matrices a plane frame gives (a few hundred unknowns at
 * most), where a direct method finds every pair at once and needs no starting vectors or shifts.
 */

export interface SymmetricEigen {
  /** Eigenvalues, ascending. */
  values: number[];
  /** vectors[i] is the eigenvector of values[i]; together they are orthonormal. */
  vectors: number[][];
}

/**
 * All eigenpairs of a real symmetric matrix: Householder reduction to tridiagonal form, then the
 * implicit QL method (tred2 and tql2 as in EISPACK and JAMA). Only the lower triangle is read.
 */
export function symmetricEigen(a: readonly (readonly number[])[]): SymmetricEigen {
  const n = a.length;
  // v holds the accumulated transformations; its columns are the eigenvectors.
  const v = a.map((row) => Array.from(row));
  const d = Array.from({ length: n }, () => 0);
  const e = Array.from({ length: n }, () => 0);
  if (n === 0) return { values: [], vectors: [] };

  tridiagonalize(v, d, e);
  // The QL rotations combine whole eigenvectors, so they are kept as rows, where memory is contiguous.
  const w = transpose(v);
  diagonalize(w, d, e);

  // oxlint-disable-next-line unicorn/no-array-sort -- sorts a fresh array of indices (toSorted is ES2023)
  const order = [...d.keys()].sort((i, j) => d[i] - d[j]);
  return {
    values: order.map((i) => d[i]),
    vectors: order.map((j) => w[j]),
  };
}

/** Householder reduction of v to tridiagonal form: diagonal into d, subdiagonal into e[1..]. */
function tridiagonalize(v: number[][], d: number[], e: number[]): void {
  const n = v.length;
  for (let j = 0; j < n; j++) d[j] = v[n - 1][j];

  for (let i = n - 1; i > 0; i--) {
    // Scale to avoid under/overflow.
    let scale = 0;
    let h = 0;
    for (let k = 0; k < i; k++) scale += Math.abs(d[k]);

    if (scale === 0) {
      e[i] = d[i - 1];
      for (let j = 0; j < i; j++) {
        d[j] = v[i - 1][j];
        v[i][j] = 0;
        v[j][i] = 0;
      }
    } else {
      for (let k = 0; k < i; k++) {
        d[k] /= scale;
        h += d[k] * d[k];
      }
      let f = d[i - 1];
      let g = Math.sqrt(h);
      if (f > 0) g = -g;
      e[i] = scale * g;
      h -= f * g;
      d[i - 1] = f - g;
      for (let j = 0; j < i; j++) e[j] = 0;

      // Apply the similarity transformation to the remaining columns.
      for (let j = 0; j < i; j++) {
        f = d[j];
        v[j][i] = f;
        g = e[j] + v[j][j] * f;
        for (let k = j + 1; k <= i - 1; k++) {
          g += v[k][j] * d[k];
          e[k] += v[k][j] * f;
        }
        e[j] = g;
      }
      f = 0;
      for (let j = 0; j < i; j++) {
        e[j] /= h;
        f += e[j] * d[j];
      }
      const hh = f / (h + h);
      for (let j = 0; j < i; j++) e[j] -= hh * d[j];
      for (let j = 0; j < i; j++) {
        f = d[j];
        g = e[j];
        for (let k = j; k <= i - 1; k++) v[k][j] -= f * e[k] + g * d[k];
        d[j] = v[i - 1][j];
        v[i][j] = 0;
      }
    }
    d[i] = h;
  }

  // Accumulate the transformations.
  for (let i = 0; i < n - 1; i++) {
    v[n - 1][i] = v[i][i];
    v[i][i] = 1;
    const h = d[i + 1];
    if (h !== 0) {
      for (let k = 0; k <= i; k++) d[k] = v[k][i + 1] / h;
      for (let j = 0; j <= i; j++) {
        let g = 0;
        for (let k = 0; k <= i; k++) g += v[k][i + 1] * v[k][j];
        for (let k = 0; k <= i; k++) v[k][j] -= g * d[k];
      }
    }
    for (let k = 0; k <= i; k++) v[k][i + 1] = 0;
  }
  for (let j = 0; j < n; j++) {
    d[j] = v[n - 1][j];
    v[n - 1][j] = 0;
  }
  v[n - 1][n - 1] = 1;
  e[0] = 0;
}

/** Implicit QL iterations on the tridiagonal (d, e), rotating the eigenvectors (rows of w) along. */
function diagonalize(w: number[][], d: number[], e: number[]): void {
  const n = w.length;
  for (let i = 1; i < n; i++) e[i - 1] = e[i];
  e[n - 1] = 0;

  let f = 0;
  let tst1 = 0;
  const eps = Number.EPSILON;
  for (let l = 0; l < n; l++) {
    // Find a small subdiagonal element.
    tst1 = Math.max(tst1, Math.abs(d[l]) + Math.abs(e[l]));
    let m = l;
    while (m < n) {
      if (Math.abs(e[m]) <= eps * tst1) break;
      m++;
    }

    // If m === l, d[l] is already an eigenvalue; otherwise iterate.
    if (m > l) {
      let iterations = 0;
      do {
        if (++iterations > 60) throw new Error("The eigenvalue iteration did not converge");

        // Compute the implicit shift.
        let g = d[l];
        let p = (d[l + 1] - g) / (2 * e[l]);
        let r = Math.hypot(p, 1);
        if (p < 0) r = -r;
        d[l] = e[l] / (p + r);
        d[l + 1] = e[l] * (p + r);
        const dl1 = d[l + 1];
        let h = g - d[l];
        for (let i = l + 2; i < n; i++) d[i] -= h;
        f += h;

        // Implicit QL transformation.
        p = d[m];
        let c = 1;
        let c2 = c;
        let c3 = c;
        const el1 = e[l + 1];
        let s = 0;
        let s2 = 0;
        for (let i = m - 1; i >= l; i--) {
          c3 = c2;
          c2 = c;
          s2 = s;
          g = c * e[i];
          h = c * p;
          r = Math.hypot(p, e[i]);
          e[i + 1] = s * r;
          s = e[i] / r;
          c = p / r;
          p = c * d[i] - s * g;
          d[i + 1] = h + s * (c * g + s * d[i]);
          const wi = w[i];
          const wi1 = w[i + 1];
          for (let k = 0; k < n; k++) {
            h = wi1[k];
            wi1[k] = s * wi[k] + c * h;
            wi[k] = c * wi[k] - s * h;
          }
        }
        p = (-s * s2 * c3 * el1 * e[l]) / dl1;
        e[l] = s * p;
        d[l] = c * p;
      } while (Math.abs(e[l]) > eps * tst1);
    }
    d[l] += f;
    e[l] = 0;
  }
}

/**
 * All eigenpairs of K x = lambda M x, for symmetric K and symmetric positive definite M. With
 * M = L L^T, it is the standard problem (L^-1 K L^-T) y = lambda y and x = L^-T y, so the vectors come
 * out M-orthonormal: x_i^T M x_j = delta_ij.
 */
export function generalizedSymmetricEigen(
  k: readonly (readonly number[])[],
  m: readonly (readonly number[])[]
): SymmetricEigen {
  const l = cholesky(m);

  // C = L^-1 K L^-T: Y = L^-1 K, then C = C^T = L^-1 Y^T.
  const c = forwardSubstitute(l, transpose(forwardSubstitute(l, k)));

  const { values, vectors } = symmetricEigen(c);
  return { values, vectors: transpose(backSubstitute(l, transpose(vectors))) };
}

/** Lower triangular L with L L^T = a; throws unless a is positive definite. */
export function cholesky(a: readonly (readonly number[])[]): number[][] {
  const n = a.length;
  const l = a.map(() => Array.from({ length: n }, () => 0));
  for (let j = 0; j < n; j++) {
    let sum = a[j][j];
    for (let k = 0; k < j; k++) sum -= l[j][k] * l[j][k];
    // Relative to the diagonal: a singular matrix leaves round-off here, not an exact zero.
    if (!(sum > 1e-11 * a[j][j])) throw new RangeError("The matrix is not positive definite");
    const ljj = Math.sqrt(sum);
    l[j][j] = ljj;
    for (let i = j + 1; i < n; i++) {
      let s = a[i][j];
      for (let k = 0; k < j; k++) s -= l[i][k] * l[j][k];
      l[i][j] = s / ljj;
    }
  }
  return l;
}

/** L^-1 B, a row at a time, so every step runs along contiguous rows. */
export function forwardSubstitute(l: readonly (readonly number[])[], b: readonly (readonly number[])[]): number[][] {
  const x: number[][] = [];
  for (let i = 0; i < l.length; i++) {
    const row = Array.from(b[i]);
    for (let k = 0; k < i; k++) {
      const lik = l[i][k];
      if (lik === 0) continue;
      const xk = x[k];
      for (let j = 0; j < row.length; j++) row[j] -= lik * xk[j];
    }
    for (let j = 0; j < row.length; j++) row[j] /= l[i][i];
    x.push(row);
  }
  return x;
}

/** L^-T Y, a row at a time like forwardSubstitute. */
export function backSubstitute(l: readonly (readonly number[])[], y: readonly (readonly number[])[]): number[][] {
  const n = l.length;
  const x: number[][] = Array.from({ length: n });
  for (let i = n - 1; i >= 0; i--) {
    const row = Array.from(y[i]);
    for (let k = i + 1; k < n; k++) {
      const lki = l[k][i];
      if (lki === 0) continue;
      const xk = x[k];
      for (let j = 0; j < row.length; j++) row[j] -= lki * xk[j];
    }
    for (let j = 0; j < row.length; j++) row[j] /= l[i][i];
    x[i] = row;
  }
  return x;
}

function transpose(a: readonly (readonly number[])[]): number[][] {
  return a.map((_, j) => a.map((row) => row[j]));
}
