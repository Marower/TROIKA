# SPDX-License-Identifier: Apache-2.0

cmake_minimum_required(VERSION 3.20.0)

find_package(Zephyr REQUIRED HINTS $ENV{ZEPHYR_BASE})
project(moving_average)

target_compile_definitions(app PRIVATE 
    ARM_MATH_LOOPUNROLL 
    ARM_MATH_SIMD
)
target_sources(app PRIVATE
    src/main.c
    src/TROIKA.c
    src/preprocessing.c
    src/signal_decomposition.c
    src/SSR.c
    src/spectral_peak_tracking.c)
