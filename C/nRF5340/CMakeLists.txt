# SPDX-License-Identifier: Apache-2.0

cmake_minimum_required(VERSION 3.20.0)

find_package(Zephyr REQUIRED HINTS $ENV{ZEPHYR_BASE})
project(moving_average)

target_compile_definitions(app PRIVATE 
    ARM_MATH_LOOPUNROLL 
    ARM_MATH_SIMD
)
target_include_directories(app PRIVATE ../TROIKA)

target_sources(app PRIVATE
    src/main.c
    ../TROIKA/TROIKA.c
    ../TROIKA/preprocessing.c
    ../TROIKA/signal_decomposition.c
    ../TROIKA/SSR.c
    ../TROIKA/spectral_peak_tracking.c)
