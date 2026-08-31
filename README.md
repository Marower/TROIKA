# TROIKA 

<!-- 
//TODOs: 
- Optimize SVD to run on NRF, reduce amount of required RAM
- Prepare publication for ACM Transactions on Embedded Computing Systems
- In OpenWearable implementation add spectrum plot with visualization of tracked frequency
-->
## Repo Structure
```text
.
├── C/                       # C implementation & target platforms
│   ├── TROIKA/              # Core TROIKA implementation using CMSIS
│   ├── laptop/              # Host evaluation (tested on macOS M1 & IEEE_SPC_2015 dataset)
│   └── nRF5340/             # Nordic nRF5340 dev kit firmware project
├── OpenWearables/           # Flutter/Dart integration (see OpenEarable app ecosystem)
│   └── heart_tracker/       # TROIKA algorithm implemented as a Dart mobile application
├── Python/                  # Python implementation & bindings
│   ├── TROIKA_CMSIS/        # Python wrapper around CMSIS implementation
│   ├── TROIKA-CMSIS.ipynb   # Jupyter notebook for testing the CMSIS wrapper
│   └── run_TROIKA.py        # Main entry point to evaluate TROIKA on datasets
└── datasets/                # Local data storage (drop IEEE_SPC_2015 dataset here)
```

## Author
👤 **Marek Zylinski**

* Github: [@marower](https://github.com/marower)
* LinkedIn: [@marek-zylinski](https://linkedin.com/in/marek-zylinski)