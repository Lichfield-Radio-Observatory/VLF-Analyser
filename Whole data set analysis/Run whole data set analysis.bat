@echo off
rem VLF Analyser V2.5 BETA - analyse every recording of every receiver (UKRAA, SuperSID, LRO 134 cm loop).
rem Results go to the results folder here. It can be stopped (close this window) and started again.
rem A window asks where your recordings are (V2.5).
cd /d "%~dp0"
title VLF Analyser V2.5 - whole data set analysis
set PY=py -3.13
%PY% -c "import numpy, matplotlib" >nul 2>&1 || set PY=python
%PY% VLF_whole_dataset_analysis_V2.5.py
pause
