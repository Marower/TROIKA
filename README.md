# TROIKA 

<!-- 
//TODOs: 
- Optimize SVD to run on NRF, reduce amount of required RAM
- Prepare publication for ACM Transactions on Embedded Computing Systems
- In OpenWearable implementation add spectrum plot with visualization of tracked frequency
-->
## Structure
.
├── implementation-a/    # Direct/Baseline implementation (e.g., NumPy/PyTorch)
│   ├── main.py          # Entry point for Implementation A
│   └── config.yaml      # Architecture parameters
├── implementation-b/    # Optimized/Distributed variant (e.g., JAX/Distributed)
│   ├── train.py         # Entry point for Implementation B
│   └── utils/           # Variant-specific helpers
├── implementation-c/    # Lightweight/Edge variant (e.g., ONNX/TensorRT)
│   └── inference.py     # Entry point for Implementation C
├── core/                # Shared TROIKA core modules & base classes
├── data/                # Preprocessing scripts & sample datasets
└── docs/                # Extended documentation and benchmark results

## Author
👤 **Marek Zylinski**

* Github: [@marower](https://github.com/marower)
* LinkedIn: [@marek-zylinski](https://linkedin.com/in/marek-zylinski)