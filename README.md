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
├── C/                       # C implementation 
│   ├── TROIKA/              # Core TROIKA implementation using CMSIS
│   ├── laptop/              # Library evaluation (tested on macOS M1 & IEEE_SPC_2015 dataset)
│   └── nRF5340/             # Nordic nRF5340 project
├── OpenWearables/           # Flutter/Dart integration (see https://github.com/OpenEarable/app.git)
│   └── heart_tracker/       # TROIKA algorithm implemented as a Dart mobile application in OpenEarable app
├── Python/                  # Python implementation 
│   ├── TROIKA_CMSIS/        # TROIKA implementation using CMSIS Python wrapper
│   ├── TROIKA-CMSIS.ipynb   # Jupyter notebook for testing the CMSIS wrapper
│   └── run_TROIKA.py        # Main entry point to evaluate Python TROIKA implementation on datasets
└── datasets/                # Local data storage (drop IEEE_SPC_2015 dataset here)
```

## Prerequisites:
Before building and running the embedded TROIKA library, ensure you have set up the required development environment:

1.	nrF Connect SDK
https://academy.nordicsemi.com/courses/nrf-connect-sdk-fundamentals/

2.	CMSIS-DSP Integration in Zephyr:
https://docs.nordicsemi.com/bundle/ncs-latest/page/zephyr/samples/modules/cmsis_dsp/moving_average/README.html#cmsis-dsp-moving-average

3.	Python wraper for CMSIS-DSP:
https://learn.arm.com/learning-paths/embedded-and-microcontrollers/cmsisdsp-dev-with-python/how-to-2/

## Author
👤 **Marek Zylinski**

* Github: [@marower](https://github.com/marower)
* LinkedIn: [@marek-zylinski](https://linkedin.com/in/marek-zylinski)