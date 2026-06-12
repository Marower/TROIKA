import 'dart:math';
import 'dart:typed_data';
import 'package:ml_linalg/matrix.dart';
import 'package:ml_linalg/linalg.dart';
import 'package:scidart/scidart.dart';
import 'package:scidart/numdart.dart';

/*To utilize these math extensions for your custom detector pipeline,
 open up your project's root pubspec.yaml file and register them under
 your dependencies block:
    scidart: ^0.0.2-dev.1 # For DSP, FFTs, and Peak finding
    ml_linalg: ^13.12.0    # For SIMD hardware-accelerated matrix math
 And run command:
    flutter pub get
 */

int globalNPrevious = -1;
int deltaS = 16;
int h = 0;
double threshold = 0.0;

class TroikaDetector {
  const TroikaDetector();

  /// Takes a raw window of PPG data and a corresponding window of motion data,
  /// then calculates the final heart rate BPM.
  double? calculateHeartRate({
    required List<double> ppgData,
    required List<double> motionData,
    required double sampleFreqHz,
  }) {
    if (ppgData.isEmpty) return null;

    // O. TODO: Check stream aligment for now lets assume that everything is ok
    // Signal frequencies are hard coded in hear_tracker_page.dart

    // 1. Preprocessing, bandpass filtering
    final int numSamples = 1000;

    // Design the Bandpass Filter using firwin
    final int numtaps = 31; // Filter length (must be odd for bandpass filters)

    // Gradient step
    final double mu = 0.05;
    final int iterations = 30;
    final int sparsity = 30;
    // Define lower and upper cutoffs for the passband (e.g., 35Hz to 75Hz)
    double lowFreq = 0.5;
    double highFreq = 4.0;
    var cutoffFrequencies = Array([lowFreq, highFreq]);

    // Generate the filter coefficients (b)
    // TODO: This operation should be done once during initialization
    // pass_zero: false means 0 Hz (DC) is blocked, making it a bandpass
    var b = firwin(
        numtaps,
        cutoffFrequencies,
        pass_zero: false,
        fs: sampleFreqHz
    );
    // For an FIR filter, the denominator coefficients 'a' is simply [1.0]
    var a = Array([1.0]);
    // Apply the filter using lfilter
    var filteredPPG = lfilter(b, a, Array(ppgData));
    var filteredMagnitude = lfilter(b, a, Array(motionData));

    // 2. Signal Decomposition


    // 3. Temporal Difference Operation
    for (int i = 0; i < (filteredPPG.length - 1); i++) {
      filteredPPG[i] = filteredPPG[i] - filteredPPG[i + 1];
    }
    filteredPPG[filteredPPG.length - 1] = 0;
    // Convert to vector, PPG will be not modified
    final vectorPPG = Vector.fromList(filteredPPG, dtype: DType.float32);
    // 4. Sparse Signal Reconstruction (SSR) for spectrum estimation

    final int kMin = (lowFreq * numSamples / sampleFreqHz).floor();
    final int kMax = (highFreq * numSamples / sampleFreqHz).ceil();
    final int density = 200;

    double step = (kMax - kMin) / (density - 1);
    // TODO: phi Matrixes should be initialized once
    // Generate the Real Matrix (cos)
    final phiMatrixRe = Matrix.fromRows(
        List.generate(numSamples, (r) =>
            Vector.fromList(
                List.generate(density, (c) =>
                    cos((2 * pi / numSamples) * r * (kMin + (c * step)))),
                dtype: DType.float32
            )),
        dtype: DType.float32
    );

    // 2. Generate the Imaginary Matrix (sin)
    final phiMatrixIm = Matrix.fromRows(
        List.generate(numSamples, (r) =>
            Vector.fromList(
                List.generate(density, (c) =>
                    sin((2 * pi / numSamples) * r * (kMin + (c * step)))),
                dtype: DType.float32
            )),
        dtype: DType.float32
    );
    final phiMatrixReTransposed = phiMatrixRe.transpose();
    final phiMatrixImTransposed = phiMatrixIm.transpose();

    // Setup mutable Data Arrays (Dart Lists) filled with zeros
    List<double> xReArray = List.generate(density, (_) => 0.0);
    List<double> xImArray = List.generate(density, (_) => 0.0);
    for (int idx = 0; idx < iterations; idx++) {
      // Convert arrays to SIMD Vectors right when you need to do the math
      final xRe = Vector.fromList(xReArray, dtype: DType.float32);
      final xIm = Vector.fromList(xImArray, dtype: DType.float32);

      List<double> predictionReArray = List.generate(numSamples, (_) => 0.0);
      List<double> predictionImArray = List.generate(numSamples, (_) => 0.0);

      for (int i = 0; i < numSamples; i++) {
        // Calculate Prediction
        final phiRowRe = phiMatrixRe.getRow(i);
        final phiRowIm = phiMatrixIm.getRow(i);

        // Perform the complex multiplication-accumulation for just this single row
        // real_accum = (ph_re * x_re) - (ph_im * x_im)
        predictionReArray[i] = phiRowRe.dot(xRe) - phiRowIm.dot(xIm);
        // imag_accum = (ph_re * x_im) + (ph_im * x_re)
        predictionImArray[i] = phiRowRe.dot(xIm) + phiRowIm.dot(xRe);
      }

      //Calculate Residual error
      final predictionReVector = Vector.fromList(
          predictionReArray, dtype: DType.float32);
      final predictionImVector = Vector.fromList(
          predictionImArray, dtype: DType.float32);
      final residualReError = vectorPPG - predictionReVector;
      final residualImError = predictionImVector * -1.0;

      List<double> gradientReArray = List.generate(density, (_) => 0.0);
      List<double> gradientImArray = List.generate(density, (_) => 0.0);

      // Gradient Step: x = x + mu * (Phi_real_T @ residual)
      for (int i = 0; i < density; i++) {
        final phiTRowRe = phiMatrixReTransposed.getRow(i);
        final phiTRowIm = phiMatrixImTransposed.getRow(i);

        // Perform the complex multiplication-accumulation for just this single row
        // real_accum = (ph_re * x_re) + (ph_im * x_im)
        gradientReArray[i] = (phiTRowRe.dot(residualReError) + phiTRowIm.dot(residualImError));

        // grad_im = (ph_re * res_im) - (ph_im * res_re)
        gradientImArray[i] = (phiTRowRe.dot(residualImError) - phiTRowIm.dot(residualReError));
      }
      // Update x
      xReArray =
          List.generate(density, (i) => xReArray[i] + (gradientReArray[i] * mu));
      xImArray =
          List.generate(density, (i) => xImArray[i] + (gradientImArray[i] * mu));

      // Compute magnitudes utilizing element-wise math and SIMD acceleration
      // This performs: sqrt( (xRe * xRe) + (xIm * xIm) )
      final List<double> magnitudesList = List.generate(density, (i) => sqrt((xReArray[i] * xReArray[i]) +
          (xImArray[i] * xImArray[i])));

      List<int> sortedIndexes = List.generate(density, (i) => i);

      //  Sort the indexes by comparing the values inside the magnitudesList
      sortedIndexes.sort((a, b) =>
          magnitudesList[b].compareTo(magnitudesList[a]));

      // Extract top K highest peak indexes
      List<int> topKIndexes = sortedIndexes.sublist(0, sparsity);

      // Initialize fresh output arrays filled with 0.0
      List<double> filteredXRe = List.generate(density, (_) => 0.0);
      List<double> filteredXIm = List.generate(density, (_) => 0.0);

      // 5. Only copy values at the winning peak positions
      for (int idx in topKIndexes) {
        filteredXRe[idx] = xReArray[idx];
        filteredXIm[idx] = xImArray[idx];
      }
      xReArray = filteredXRe;
      xImArray = filteredXIm;
    }
    final xReFinal = Vector.fromList(xReArray, dtype: DType.float32);
    final xImFinal = Vector.fromList(xImArray, dtype: DType.float32);

    // Final result of RRS
    final List<double> magnitudesList = List.generate(
        xReFinal.length, (i) =>
        sqrt((xReFinal[i] * xReFinal[i]) + (xImFinal[i] * xImFinal[i]))
    );
    final List<double> frequencies = List.generate(density, (i) => (kMin +
        (i * ((kMax - kMin) / (density - 1)))) * sampleFreqHz / numSamples);
    // 5. Spectral Peak Tracking

    double maxValue = magnitudesList.reduce(max);
    int maxIndex = magnitudesList.indexOf(maxValue);
    int estimatedIndex = 0;
    if (maxIndex >= 0) {
      // Dummy calculation outcome
      if(globalNPrevious<0.0)
      {
        globalNPrevious = maxIndex;
        estimatedIndex = maxIndex;
        threshold = magnitudesList[maxIndex];
        deltaS = 16;
        h = 0;
      }
      else {
        int minSearch = (globalNPrevious - deltaS).round();
        int maxSearch = (globalNPrevious + deltaS).round();

        if (minSearch < 0) minSearch = 0;
        if (maxSearch > density) maxSearch = density;
        List<int> findThreeHighestPeaks(List<double> magnitudes, int minIdx, int maxIdx) {
          List<double> maxValues = [0.0, 0.0, 0.0];
          List<int> maxIdxs = [-1, -1, -1];
          int toFind = maxValues.length;

          for (int idx = minIdx; idx < maxIdx; idx++) {
            // 30% threshold check (0.7 * threshold in your logic blocks below that)
            if (magnitudes[idx] > (0.3 * threshold)) {
              int result = -1;
              for (int i = 0; i < toFind; i++) {
                if (maxValues[toFind - i - 1] > magnitudes[idx]) {
                  break;
                }
                result = i;
              }

              if (result > -1) {
                if (result > 0) {
                  maxValues[2] = maxValues[1];
                  maxIdxs[2] = maxIdxs[1];
                }
                if (result > 1) {
                  maxValues[1] = maxValues[0];
                  maxIdxs[1] = maxIdxs[0];
                }
                maxValues[toFind - result - 1] = magnitudes[idx];
                maxIdxs[toFind - result - 1] = idx;
              }
            }
          }
          // Filter out unassigned placeholder slots (-1)
          return maxIdxs.where((x) => x != -1).toList();
        }

        // Find fundamental candidates
        List<int> r0 = findThreeHighestPeaks(magnitudesList, minSearch, maxSearch);

        // Set another search range for the first-order harmonic
        List<int> r1 = [];
        if (2 * globalNPrevious < density) {
          int minSearchH = ((2 * globalNPrevious) - deltaS).round();
          int maxSearchH = ((2 * globalNPrevious) + deltaS).round();
          if (minSearchH < 0) minSearchH = 0;
          if (maxSearchH > density) maxSearchH = density;

          r1 = findThreeHighestPeaks(magnitudesList, minSearchH, maxSearchH);
        }
        if (r0.isNotEmpty) {
          h = 0; // Reset consecutive missing count
          double tolerance = 0.06;
          //TODO: fill this part
          if (r1.isNotEmpty) {

          }
        } else {
          // Case 3: No valid tracking peaks found. Keep history state intact.
          estimatedIndex = globalNPrevious;
          h += 1;
        }

      }
      double estimatedHR = frequencies[estimatedIndex] * 60.0;
      return estimatedHR;
    }
    else {
      return 0.0;
    }
  }
}