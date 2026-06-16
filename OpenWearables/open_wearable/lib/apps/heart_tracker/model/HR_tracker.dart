//TODO: Add spectrum plot with visualization of tracked frequency
import 'dart:async';
import 'dart:math';
import 'dart:isolate';
import 'troika_detector.dart';

enum PpgSignalQuality { unavailable, bad, fair, good }

class PpgOpticalSample {
  final int timestamp;
  final double red;
  final double ir;
  final double green;
  final double ambient;
  const PpgOpticalSample({required this.timestamp, required this.red, required this.ir, required this.green, required this.ambient});
}

class PpgMotionSample {
  final int timestamp;
  final double x; final double y; final double z;
  const PpgMotionSample({required this.timestamp, required this.x, required this.y, required this.z});
  double get magnitude => sqrt((x * x) + (y * y) + (z * z));
}

/// A simple data capsule to securely ship primitives across ports
class _DetectorWorkPacket {
  final List<double> ppgSnapshot;
  final List<double> motionSnapshot;
  final double sampleFreq;

  _DetectorWorkPacket({
    required this.ppgSnapshot,
    required this.motionSnapshot,
    required this.sampleFreq,
  });
}

class PpgFilter {
  final Stream<PpgOpticalSample> inputStream;
  final Stream<PpgMotionSample>? motionStream;
  final double sampleFreq;
  final int timestampExponent;

  StreamController<(int, double)>? _displaySignalController;
  StreamController<double?>? _heartRateController;
  StreamController<PpgSignalQuality>? _signalQualityController;

  StreamSubscription<PpgOpticalSample>? _inputSubscription;
  StreamSubscription<PpgMotionSample>? _motionSubscription;

  // --- Long-Lived Isolate Control Handles ---
  Isolate? _workerIsolate;
  SendPort? _workerSendPort;
  ReceivePort? _uiReceivePort;

  // Pipeline Buffer Variables
  final List<double> _ppgBuffer = [];
  final List<double> _motionBuffer = [];
  int _samplesCounter = 0;

  static const int _maxBufferSize = 1000;
  static const int _triggerInterval = 200;

  PpgFilter({required this.inputStream, required this.sampleFreq, required this.timestampExponent, this.motionStream});

  void initialize() async {
    _cancelSubscriptions();
    _tearDownIsolate();

    // Re-instantiate fresh controllers
    if (_displaySignalController == null || _displaySignalController!.isClosed) {
      _displaySignalController = StreamController<(int, double)>.broadcast();
    }
    if (_heartRateController == null || _heartRateController!.isClosed) {
      _heartRateController = StreamController<double?>.broadcast();
    }
    if (_signalQualityController == null || _signalQualityController!.isClosed) {
      _signalQualityController = StreamController<PpgSignalQuality>.broadcast();
    }

    // Setup the receiving end of our communication pipe on the main UI thread
    _uiReceivePort = ReceivePort();

    // Spawn the long-lived background isolate
    _workerIsolate = await Isolate.spawn(_backgroundWorkerEntryPoint, _uiReceivePort!.sendPort);

    // Listen to incoming messages coming back up from the background isolate
    _uiReceivePort!.listen((message) {
      if (message is SendPort) {
        // The first thing the worker sends us is its own address port
        _workerSendPort = message;
      } else if (message is double?) {
        // Subsequent messages are computed BPM numbers!
        if (message != null && _heartRateController != null && !_heartRateController!.isClosed) {
          _heartRateController!.add(message);
          _signalQualityController?.add(PpgSignalQuality.good);
        }
      }
    });

    // PIPELINE 1: Motion Stream
    if (motionStream != null) {
      _motionSubscription = motionStream!.listen((PpgMotionSample motionSample) {
        _motionBuffer.add(motionSample.magnitude);
        if (_motionBuffer.length > _maxBufferSize) _motionBuffer.removeAt(0);
      });
    }

    // PIPELINE 2: PPG Input Stream
    _inputSubscription = inputStream.listen(
          (PpgOpticalSample sample) {
        if (_displaySignalController != null && !_displaySignalController!.isClosed) {
          _displaySignalController!.add((sample.timestamp, sample.red));
        }

        _ppgBuffer.add(sample.ir);
        _samplesCounter++;
        if (_ppgBuffer.length > _maxBufferSize) _ppgBuffer.removeAt(0);

        if (_samplesCounter % _triggerInterval == 0) {
          if ((_ppgBuffer.length == _maxBufferSize)&& (_motionBuffer.length == _maxBufferSize)){

            // Snapshot lists to safely cross memory domains
            final ppgSnapshot = List<double>.from(_ppgBuffer);
            final motionSnapshot = List<double>.from(_motionBuffer);

            // 4. Send data down the pipe to the worker if it's awake and ready
            if (_workerSendPort != null) {
              _workerSendPort!.send(_DetectorWorkPacket(
                ppgSnapshot: ppgSnapshot,
                motionSnapshot: motionSnapshot,
                sampleFreq: sampleFreq,
              ),);
            }
          }
        }
      },
      onError: (err) => print("PPG stream error: $err"),
    );
  }

  /// THE BACKGROUND WORKER SANDBOX (Runs completely detached in memory)
  static void _backgroundWorkerEntryPoint(SendPort uiSendPort) {
    // 1. CRITICAL FIX: Remove 'const'. Instantiating this as a standard, regular object
    // guarantees it is allocated completely from scratch deep inside this isolate's private heap.
    // It has zero lingering structural ties back to the main thread's global cache memory.
    final TroikaDetector statefulDetector = TroikaDetector();

    // 2. Open a port so this background worker can hear requests from the UI thread
    final workerReceivePort = ReceivePort();

    // 3. Send our receiving address port back up to the main UI thread
    uiSendPort.send(workerReceivePort.sendPort);

    // 4. Start processing incoming items sequentially as they drop into the channel
    workerReceivePort.listen((message) {
      if (message is _DetectorWorkPacket) {
        //try {
          // Execute the calculation on the stable, persistent detector instance
          final double? bpmResult = statefulDetector.calculateHeartRate(
            ppgData: message.ppgSnapshot,
            motionData: message.motionSnapshot,
            sampleFreqHz: message.sampleFreq,
          );

          // Toss the computed answer back up to the UI thread
          uiSendPort.send(bpmResult);
        //} catch (e) {
          // Catch errors inside the isolate so it doesn't silently die
       //   print("Error inside background isolate processing loop: $e");
        //  uiSendPort.send(null);
        //}
      }
    });
  }

  // Getters
  Stream<(int, double)> get displaySignalStream => _displaySignalController?.stream ?? const Stream.empty();
  Stream<double?> get heartRateStream => _heartRateController?.stream ?? const Stream.empty();
  Stream<PpgSignalQuality> get signalQualityStream => _signalQualityController?.stream ?? const Stream.empty();
//TODO: remove signalQualityStream
  void _cancelSubscriptions() {
    _inputSubscription?.cancel(); _inputSubscription = null;
    _motionSubscription?.cancel(); _motionSubscription = null;
  }

  void _tearDownIsolate() {
    _workerIsolate?.kill(priority: Isolate.immediate);
    _workerIsolate = null;
    _workerSendPort = null;
    _uiReceivePort?.close();
    _uiReceivePort = null;
  }

  void dispose() {
    _cancelSubscriptions();
    _tearDownIsolate();

    _displaySignalController?.close();
    _heartRateController?.close();
    _signalQualityController?.close();

    _ppgBuffer.clear();
    _motionBuffer.clear();
    _samplesCounter = 0;
  }
}
