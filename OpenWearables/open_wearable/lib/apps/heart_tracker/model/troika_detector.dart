import 'dart:math';
import 'package:ml_linalg/matrix.dart';
import 'package:scidart/scidart.dart';

/*To utilize these math extensions for your custom detector pipeline,
 open up your project's root pubspec.yaml file and register them under
 your dependencies block:
    scidart: ^0.0.2-dev.1 # For DSP, FFTs, and Peak finding
    ml_linalg: ^13.12.0    # For SIMD hardware-accelerated matrix math
 And run command:
    flutter pub get
 */

class troikaDetector {
  const troikaDetector();

  /// Takes a raw window of PPG data and a corresponding window of motion data,
  /// then calculates the final heart rate BPM.
  double? calculateHeartRate({
    required List<double> ppgData,
    required List<double> motionData,
    required double sampleFreqHz,
  }) {
    if (ppgData.isEmpty) return null;

    // 1. TODO: Check stream aligment for now lets assume that everything is ok
    // Signal frequencies are hard coded in hear_tracker_page.dart
    // 2. --- INSERT YOUR CUSTOM PEAK ARRANGEMENT MATH HERE ---

    // Dummy calculation outcome
    double estimatedHR = 72.0;
    return estimatedHR;
  }
}