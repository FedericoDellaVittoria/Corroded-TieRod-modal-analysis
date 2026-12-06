# Operational Modal Analysis of a Tie-Rod Subjected to Corrosion

MATLAB project for Operational Modal Analysis (OMA) and Structural Health Monitoring (SHM) of a tie-rod subjected to corrosion, based on laboratory accelerometer data across three structural conditions (sana.mat, danno_1.mat, danno_2.mat).

## Project Overview

- Signal pre-processing: conversion of accelerometer measurements from voltage [V] to acceleration [m/s²] using sensor sensitivity (0.01 V/(m/s²)) and spectral analysis with a Hanning window and 50% overlap.
- Modal identification (FDD / NExT): estimation of natural frequencies via Peak Picking on the first singular value spectrum of the PSD matrix and mode shape extraction from the corresponding eigenvectors.
- Comparison and damage assessment (MAC): computation of the Modal Assurance Criterion to validate candidate peaks (resolving uncertainty between closely spaced frequencies) and compare the healthy structure against Damage 1 and Damage 2.

## Repository Structure

- main.m — main script running the analysis pipeline.
- data/ — .mat data files (sana.mat, danno_1.mat, danno_2.mat).
- docs/Corroded_tierod_modal_analysis.pdf — project report/presentation.

## Authors

Federico Della Vittoria and 5 students of Politecnico di Milano.