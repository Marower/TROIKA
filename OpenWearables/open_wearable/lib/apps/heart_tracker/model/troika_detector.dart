/* 16.06.2026 - Application works show number but required debugging
* - check decomposition step and sparse signal reconstruction
* - It will be nice to have some file stream source - play data from file
*   instead of live stream.
* - check computation time
* - do all TODO
* - add licence and author          */

import 'dart:typed_data';
import 'package:ml_linalg/linalg.dart';
import 'package:scidart/scidart.dart';
import 'package:scidart/numdart.dart';
import 'fast_svd.dart';
import 'package:fftea/fftea.dart'; // Import the fast FFT engine

/*To utilize these math extensions for your custom detector pipeline,
 open up your project's root pubspec.yaml file and register them under
 your dependencies block:
    scidart: ^0.0.2-dev.1 # For DSP, FFTs, and Peak finding
    ml_linalg: ^13.12.0    # For SIMD hardware-accelerated matrix math
    fftea: ^1.5.0+1
 And run command:
    flutter pub get
 */

int globalNPrevious = -1;
double freqHR = -1.0;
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

    // O. TODO: Check stream alignment for now lets assume that everything is ok
    // Signal frequencies are hard coded in hear_tracker_page.dart



    /// 1. Preprocessing, bandpass filtering, windowing
    final int numSamples = ppgData.length;

    // Design the Bandpass Filter using firwin
    final int numtaps = 31; // Filter length (must be odd for bandpass filters)

    // Gradient step
    final double mu = 0.05;
    final int iterations = 30;
    final int sparsity = 40;
    // Define lower and upper cutoffs for the passband (e.g., 35Hz to 75Hz)
    double lowFreq = 0.6;
    double highFreq = 4.0;
    var cutoffFrequencies = Array([lowFreq, highFreq]);

    // Generate the filter coefficients (b)
    // TODO: This operation should be done once during initialization
    // pass_zero: false means 0 Hz (DC) is blocked, making it a bandpass
    var b = firwin(
        numtaps,
        cutoffFrequencies,
        pass_zero: false,
        fs: sampleFreqHz,
    );
    // For an FIR filter, the denominator coefficients 'a' is simply [1.0]
    var a = Array([1.0]);
    // Apply the filter using lfilter
    var filteredPPG = lfilter(b, a, Array(ppgData));
    var filteredMagnitude = lfilter(b, a, Array(motionData));
    // Window the data
    // Generates an array of Hamming window coefficients of a given length
    List<double> generateHammingWindow(int length) {
      return List<double>.generate(length, (n) {
        return 0.54 - 0.46 * cos((2 * pi * n) / (length - 1));
      });
    }

    final List<double> hammingWindow = generateHammingWindow(numSamples);

    // Apply the window element-wise to the PPG array
    final List<double> windowedPPG = List<double>.generate(numSamples, (i) {
      return filteredPPG[i] * hammingWindow[i];
    });

    // Apply the window element-wise to the Motion array
    final List<double> windowedMagnitude = List<double>.generate(numSamples, (i) {
      return filteredMagnitude[i] * hammingWindow[i];
    });



    /// 2. Signal Decomposition
    // Embedding
    final int L = 600;
    final int K = numSamples - L + 1;

    final Y = Matrix.fromRows(
        List.generate(L, (i) => Vector.fromList(windowedPPG.sublist(i, i + K))),
    );
    final A = Y * Y.transpose();

    // SVD
    final svd = powerIterationSVD(A, 30);
    final Matrix U = svd.U; // Size: (L x k)
    final Vector S = svd.S;

    // Grouping
    final int nFFT = 1024;
    final fftEngine = FFT(nFFT);
    // A Real FFT yields unique frequency bins up to (nFft / 2)
    final int halfBins = (nFFT / 2).floor();

    // Estimate dominant frequencies in Acc
    final int componentLength = windowedMagnitude.length;
    List<double> paddedSignal = List<double>.generate(nFFT, (j) =>
    j < componentLength ? windowedMagnitude[j] : 0.0,
    );
    final Float64x2List fftMagnitudeOutputComplex = fftEngine.realFft(paddedSignal);
    List<double> accMagnitudes = fftMagnitudeOutputComplex.take(halfBins).map((bin)
      => sqrt(bin.x * bin.x + bin.y * bin.y),).toList();

    double sum = accMagnitudes.reduce((a, b) => a + b);
    double mean = sum / accMagnitudes.length;

    // Calculate Standard Deviation
    double varianceSum = accMagnitudes
        .map((x) => pow(x - mean, 2))
        .reduce((a, b) => a + b)
        .toDouble();

    double std = sqrt(varianceSum / (accMagnitudes.length-1));
    final double accThreshold = mean + 0.7 * std;

    List<double> accFrequencies = [];
    for (int i = 0; i < accMagnitudes.length; i++)
      {
        if (accMagnitudes[i]>accThreshold)
          {
            final double freq = (i*sampleFreqHz)/nFFT;
            if ((freq<lowFreq) || (freq> highFreq))
              {
                accFrequencies.add(freq);
              }
          }
      }

    // Estimate dominant frequencies of left-singular vectors (U)
    final int numComponents = U.columns.length;

    List<double> uDominantFrequencies = List<double>.filled(numComponents, 0.0);

    for (int i = 0; i < numComponents; i++) {
      Vector componentVector = U.getColumn(i);

      final int componentLength = componentVector.length;
      List<double> paddedSignal = List<double>.generate(nFFT, (j) =>
      j < componentLength ? componentVector[j] : 0.0,
      );
      final Float64x2List fftOutputComplex = fftEngine.realFft(paddedSignal);
      double peakValue = -double.infinity;
      int peakIndex = 0;


      for (int idx = 0; idx < halfBins; idx++) {
        // fftea packs complex components into SIMD lanes: lane.x = real, lane.y = imaginary
        final Float64x2 complexBin = fftOutputComplex[idx];
        final double real = complexBin.x;
        final double imag = complexBin.y;

        // Complex Magnitude = sqrt(real^2 + imag^2)
        final double magnitude = sqrt((real * real) + (imag * imag));

        // Track the absolute highest amplitude frequency bin
        if (magnitude > peakValue) {
          peakValue = magnitude;
          peakIndex = idx;
        }
      }

      double dominantFrequencyHz = (peakIndex * sampleFreqHz) / nFFT;
      uDominantFrequencies[i] = dominantFrequencyHz;
    }


    // Reconstructing
    Matrix trajectoryReconstructed = Matrix.fromRows(
        List.generate(L, (_) => Vector.zero(K)),
    );

    for (int i = 0; i < S.length; i++) {
      double sigma = S[i];
      if (sigma == 0)
        { // It's 0 so skip
          continue;
        }
      if (uDominantFrequencies[i]<lowFreq)
        {// Skip components outside HR range
          continue;
        }
      if (uDominantFrequencies[i]>highFreq)
        {
          continue;
        }
      var movementArtefact = false;
      for (double freq in accFrequencies) {
        if((uDominantFrequencies[i]-freq).abs()<0.2)
          {
            if ((uDominantFrequencies[i]-freqHR).abs()>0.2)
             {
               movementArtefact = true;
               break;
             }
          }
      }
      if (movementArtefact)
        {
          continue;
        }
      Matrix uCol2d = Matrix.fromColumns([U.getColumn(i)]);
      Vector vRowVector = U.getColumn(i);
      if (vRowVector.length < K) {
        vRowVector = Vector.fromList(
            List<double>.generate(K, (idx) => idx < vRowVector.length ? vRowVector[idx] : 0.0),
        );
      } else if (vRowVector.length > K) {
        vRowVector = Vector.fromList(vRowVector.take(K).toList());
      }
      Matrix vRow2d = Matrix.fromRows([vRowVector]);

      Matrix componentMatrix = uCol2d * vRow2d; // Result: (600 x 600)
      Matrix scaledComponentMatrix = componentMatrix * sigma;
      trajectoryReconstructed = trajectoryReconstructed + scaledComponentMatrix;
    }

    List<double> reconstructedSignal = List<double>.filled(numSamples, 0.0);
    List<int> counts = List<int>.filled(numSamples, 0);
    for (int i = 0; i < L; i++)
    {
      for (int j = 0; j < K; j++)
      {
        // The anti-diagonal index in the 1D array is simply the sum of row and column indices
        int timeIndex = i + j;

        //Accumulate the value from the matrix into the 1D signal
        reconstructedSignal[timeIndex] += trajectoryReconstructed[i][j];

        //  Increment the overlap counter for this specific time step
        counts[timeIndex] += 1;
      }
    }
    for (int i = 0; i < reconstructedSignal.length; i++) {
      if (counts[i] != 0) { // Safety check to avoid division by zero
        reconstructedSignal[i] /= counts[i];
      }
    }

    /// 3. Temporal Difference Operation
    for (int i = 0; i < (reconstructedSignal.length - 1); i++) {
      reconstructedSignal[i] = reconstructedSignal[i] - reconstructedSignal[i + 1];
    }
    reconstructedSignal[reconstructedSignal.length - 1] = 0;
    // Convert to vector, PPG will be not modified
    final vectorPPG = Vector.fromList(reconstructedSignal, dtype: DType.float32);



    /// 4. Sparse Signal Reconstruction (SSR) for spectrum estimation
    final int kMin = (lowFreq * numSamples / sampleFreqHz).floor();
    final int kMax = (highFreq * numSamples / sampleFreqHz).ceil();
    final int density = 200;

    double step = (kMax - kMin) / (density - 1);
    // TODO: phi Matrixes should be initialized once
    // Generate the Real Matrix (cos)
    final Matrix rawPhiMatrixRe = Matrix.fromRows(
        List.generate(numSamples, (r) =>
            Vector.fromList(
                List.generate(density, (c) =>
                    cos((2 * pi / numSamples) * r * (kMin + (c * step))),
                ),
                dtype: DType.float32,
            ),),
        dtype: DType.float32,
    );

    // Extract the columns, normalize each one
    final List<Vector> normalizedColumns = List.generate(density, (c) {
      // Grab the unnormalized column vector from our raw matrix
      final Vector colVector = rawPhiMatrixRe.getColumn(c);
      double norm = colVector.norm().toDouble();
      double safeNorm = norm > 1e-3 ? norm : 0.001;

      return colVector / safeNorm;
    });

    final phiMatrixRe = Matrix.fromColumns(normalizedColumns, dtype: DType.float32);

    // Generate the Imaginary Matrix
    final Matrix rawPhiMatrixIm = Matrix.fromRows(
        List.generate(numSamples, (r) =>
            Vector.fromList(
                List.generate(density, (c) =>
                    sin((2 * pi / numSamples) * r * (kMin + (c * step))),
                ),
                dtype: DType.float32,
            ),),
        dtype: DType.float32,
    );

    // Extract the columns, normalize each one
    final List<Vector> normalizedColumnsIm = List.generate(density, (c) {
      // Grab the unnormalized column vector from our raw matrix
      final Vector colVector = rawPhiMatrixIm.getColumn(c);
      double norm = colVector.norm().toDouble();
      double safeNorm = norm > 1e-3 ? norm : 0.001;

      return colVector / safeNorm;
    });

    final phiMatrixIm = Matrix.fromColumns(normalizedColumnsIm, dtype: DType.float32);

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
        // real_accumulation = (ph_re * x_re) - (ph_im * x_im)
        predictionReArray[i] = phiRowRe.dot(xRe) - phiRowIm.dot(xIm);
        // imag_accumulation = (ph_re * x_im) + (ph_im * x_re)
        predictionImArray[i] = phiRowRe.dot(xIm) + phiRowIm.dot(xRe);
      }

      //Calculate Residual error
      final predictionReVector = Vector.fromList(
          predictionReArray, dtype: DType.float32,);
      final predictionImVector = Vector.fromList(
          predictionImArray, dtype: DType.float32,);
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
          (xImArray[i] * xImArray[i]),),);

      List<int> sortedIndexes = List.generate(density, (i) => i);

      //  Sort the indexes by comparing the values inside the magnitudesList
      sortedIndexes.sort((a, b) =>
          magnitudesList[b].compareTo(magnitudesList[a]),);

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
    List<double> magnitudesList = List.generate(
        xReFinal.length, (i) =>
        sqrt((xReFinal[i] * xReFinal[i]) + (xImFinal[i] * xImFinal[i])),
    );
    final List<double> frequencies = List.generate(density, (i) => (kMin +
        (i * ((kMax - kMin) / (density - 1)))) * sampleFreqHz / numSamples,);



    /// 5. Spectral Peak Tracking
    magnitudesList = magnitudesList.map((number) => number.isFinite ? number: 0.0).toList();

    int estimatedIndex = 0;

      // Dummy calculation outcome
      if(globalNPrevious<0.0)
      {
        double maxValue = magnitudesList.reduce(max);
        int maxIndex = magnitudesList.indexOf(maxValue);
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
          if (maxSearchH >= density) {maxSearchH = (density - 1);}

          r1 = findThreeHighestPeaks(magnitudesList, minSearchH, maxSearchH);
        }
        if (r0.isNotEmpty) {
          // TODO: Check how to avoid tracking harmonics as HR
          if (r1.isNotEmpty) {
            var baseFreqs = r0.map((index) => frequencies[index]).toList();
            var harmonicFreqs = r1.map((index) => frequencies[index]).toList();
            double tolerance = 0.06;
            // Create an empty strongly-typed list for the estimates
            List<double> nEst = [];
            for (var b in baseFreqs) {
              for (var h in harmonicFreqs) {
                // In Dart, abs() is called as a method on the evaluated number
                if ((b * 2 - h).abs() <= tolerance) {
                  nEst.add(b); // Python's .append() is .add() in Dart
                }
              }
            }
            if (nEst.isEmpty) {
              estimatedIndex = 0;
              for (var r in r0)
              {
                if ((r-globalNPrevious).abs()<(estimatedIndex-globalNPrevious).abs())
                {
                  estimatedIndex = r;
                }
              }
            }
            else if (nEst.length == 1) {
              List<int> candidates = [];
              // Get indexes of candidates
              for (int i = 0; i < nEst.length; i++) {
                if (baseFreqs.contains(nEst[i])) {
                  candidates.add(r0[i]);
                }
              }
              // find the closest to previous one
              estimatedIndex = candidates[0];
              for (var r in candidates)
              {
                if ((r-globalNPrevious).abs()<(estimatedIndex-globalNPrevious).abs())
                {
                  estimatedIndex = r;
                }
              }
            }
          }
          else
          {
              estimatedIndex = r0[0];
              for (var r in r0)
              {
                if ((r-globalNPrevious).abs()<(estimatedIndex-globalNPrevious).abs())
                {
                  estimatedIndex = r;
                }
              }
          }

        } else
        {
          // Case 3: No valid tracking peaks found. Keep history state intact.
          estimatedIndex = globalNPrevious;
          deltaS += 4;
          h += 1;
          // Decay threshold by 15% on failures so it can recover from noise spikes
          threshold *= 0.85;
          // TODO: Upgrade fault detection. At some point it doesn't make sense.
          //  For example where signal is missing.
          //
          if (h > 6)
            {
              globalNPrevious = -1;
              double estimatedHR = 0.0;
              return estimatedHR;
            }
        }

      }
      if (globalNPrevious != estimatedIndex)
        {
          h = 0; // Reset consecutive missing count
          globalNPrevious = estimatedIndex;
          deltaS = 16;
        }
      else
        {
          h++;
          deltaS += 4;
        }
      freqHR = frequencies[estimatedIndex];
      double estimatedHR = frequencies[estimatedIndex] * 60.0;
      return estimatedHR;
    }

  }
