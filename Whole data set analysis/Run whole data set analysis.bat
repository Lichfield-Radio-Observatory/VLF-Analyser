@echo off
rem VLF Analyser V2.1 BETA - analyse every recording of every receiver (UKRAA, SuperSID, LRO 134 cm loop).
rem Results go to the results folder here. It can be stopped (close this window) and started again.
cd /d "%~dp0"
title VLF Analyser V2.1 - whole data set analysis
py -3.13 VLF_whole_dataset_analysis_V2.1.py
pause
