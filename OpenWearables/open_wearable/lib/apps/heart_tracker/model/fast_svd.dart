import 'dart:math';
import 'package:ml_linalg/matrix.dart';
import 'package:ml_linalg/vector.dart';

class FastSVDResult {
  final Matrix U; // Left singular vectors (N x k)
  final Vector S; // Singular values (k)
  FastSVDResult(this.U, this.S);
}

/// Computes the top 'k' singular values and vectors using simultaneous matrix power iteration.
FastSVDResult powerIterationSVD(Matrix A, int k, {int maxIterations = 10}) {
  final int n = A.rows.length;
  final random = Random();

  // 1. Initialize a random (N x k) matrix V
  final randomRows = List.generate(n, (_) =>
      Vector.fromList(List.generate(k, (_) => random.nextDouble() - 0.5))
  );
  Matrix Q = Matrix.fromRows(randomRows);

  // 2. Fast QR Decomposition helper for Orthogonalization
  // (Since we are iterating simultaneously, we need to keep the columns orthogonal)
  Matrix orthogonalize(Matrix M) {
    List<Vector> columns = [];
    for (int j = 0; j < k; j++) {
      Vector col = M.getColumn(j);
      for (var prevCol in columns) {
        double dot = col.dot(prevCol);
        col = col - (prevCol * dot); // Gram-Schmidt Projection
      }
      double norm = col.norm();
      columns.add(norm > 1e-9 ? col / norm : col);
    }
    return Matrix.fromColumns(columns);
  }

  // Orthogonalize our initial random matrix straight out of the gate
  Q = orthogonalize(Q);

  // 3. Matrix Power Iteration Loop
  // This is where the real speedup happens: A * Q is purely hardware-accelerated matrix-matrix math!
  for (int iter = 0; iter < maxIterations; iter++) {
    Matrix Z = A * Q;
    Q = orthogonalize(Z); // Keeps our subspace stable and prevents collapsing into a single dominant vector
  }

  // 4. Extract singular values using Rayleigh Quotient: S = diag(Q^T * A * Q)
  Matrix AQ = A * Q;
  List<double> sigmas = [];
  for (int j = 0; j < k; j++) {
    double sigma = Q.getColumn(j).dot(AQ.getColumn(j));
    sigmas.add(sigma);
  }

  return FastSVDResult(Q, Vector.fromList(sigmas));
}