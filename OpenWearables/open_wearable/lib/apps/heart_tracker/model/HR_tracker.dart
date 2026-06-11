// ignore_for_file: cancel_subscriptions

import 'dart:async';
import 'dart:math';

import 'troika_detector.dart';

final troikaDetector _detector = const troikaDetector();

enum PpgSignalQuality {
  unavailable,
  bad,
  fair,
  good,
}

class PpgOpticalSample {
  final int timestamp;
  final double red;
  final double ir;
  final double green;
  final double ambient;

  const PpgOpticalSample({
    required this.timestamp,
    required this.red,
    required this.ir,
    required this.green,
    required this.ambient,
  });
}

class PpgMotionSample {
  final int timestamp;
  final double x;
  final double y;
  final double z;

  const PpgMotionSample({
    required this.timestamp,
    required this.x,
    required this.y,
    required this.z,
  });

  double get magnitude => sqrt((x * x) + (y * y) + (z * z));
}

class PpgVitals {
  final double? heartRateBpm;
  final double? hrvRmssdMs;
  final PpgSignalQuality signalQuality;

  const PpgVitals({
    required this.heartRateBpm,
    required this.hrvRmssdMs,
    required this.signalQuality,
  });

  const PpgVitals.invalid({
    this.signalQuality = PpgSignalQuality.unavailable,
  })  : heartRateBpm = null,
        hrvRmssdMs = null;
}

/// Canvas Class: A blank processing canvas populated with predictable mock data.
class PpgFilter {
  final Stream<PpgOpticalSample> inputStream;
  final Stream<PpgMotionSample>? motionStream;
  final double sampleFreq;
  final int timestampExponent;

  // Internal stream controllers for broadcast outputs
  StreamController<(int, double)>? _displaySignalController;
  StreamController<double?>? _heartRateController;
  StreamController<PpgSignalQuality>? _signalQualityController;


  PpgFilter({
    required this.inputStream,
    required this.sampleFreq,
    required this.timestampExponent,
    this.motionStream,
  });

// --- YOUR CUSTOM DETECTOR PIPELINE VARIABLES ---
  final List<double> _ppgBuffer = [];
  int _samplesCounter = 0;
  static const int _maxBufferSize = 1000;
  static const int _triggerInterval = 200;

  final List<double> _motionBuffer = []; // Holds computed total movement acceleration

  void initialize() {
    // Setup broadcast controllers
    _displaySignalController = StreamController<(int, double)>.broadcast();
    _heartRateController = StreamController<double?>.broadcast();
    _signalQualityController = StreamController<PpgSignalQuality>.broadcast();
    // PIPELINE 1: Listen to the separate Motion Stream
    if (motionStream != null) {
      motionStream!.listen((PpgMotionSample motionSample) {
        // Compute the overall movement magnitude from X, Y, Z axes
        _motionBuffer.add(motionSample.magnitude);

        // Keep it capped at 1000 so it matches the size of the PPG window
        if (_motionBuffer.length > _maxBufferSize) {
          _motionBuffer.removeAt(0);
        }
      });
    }

    // PIPELINE 2: Listen to the PPG Input Stream
    inputStream.listen(
          (PpgOpticalSample sample) {
        // 'sample' is now a completely raw object containing:
        // sample.timestamp, sample.green, sample.red, sample.ir, sample.ambient
        _displaySignalController?.add((sample.timestamp, sample.red));

        // Add the fresh sample to your buffer (using green channel as an example)
        _ppgBuffer.add(sample.green);

        //  Maintain a strict maximum size of 1000 samples (Sliding Window)
        if (_ppgBuffer.length > _maxBufferSize) {
          _ppgBuffer.removeAt(0); // Evict the oldest sample
        }

        // Trigger the custom detector every 200 incoming samples
        // We also check that the buffer is full so your math doesn't run on partial data
        if (_samplesCounter % _triggerInterval == 0) {
          if (_ppgBuffer.length == _maxBufferSize)
          {
            _samplesCounter -= _triggerInterval;
            // Hand BOTH snapshots to your calculation function
            // 3. CALL YOUR SEPARATE FILE METHOD HERE
            final finalBpm = _detector.calculateHeartRate(
              ppgData: _ppgBuffer,
              motionData: _motionBuffer,
              sampleFreqHz: sampleFreq,
            );
            _heartRateController?.add(finalBpm);
            _signalQualityController?.add(PpgSignalQuality.good);
          } else {
            print("Interval hit, but buffer is still filling up... (${_ppgBuffer.length}/$_maxBufferSize)");
          }
        }
      },
      onError: (error) {
        print("An error occurred on the PPG hardware stream: $error");
      },
      onDone: () {
        print("The PPG input stream has closed down.");
      },
      cancelOnError: false,
    );


  }

  // PUBLIC GETTERS: These link straight up to your HeartTrackerPage properties
  Stream<(int, double)> get displaySignalStream => _displaySignalController?.stream ?? const Stream.empty();
  Stream<double?> get heartRateStream => _heartRateController?.stream ?? const Stream.empty();
  Stream<PpgSignalQuality> get signalQualityStream => _signalQualityController?.stream ?? const Stream.empty();


  void dispose() {
    _displaySignalController?.close();
    _heartRateController?.close();
    _signalQualityController?.close();
  }
}