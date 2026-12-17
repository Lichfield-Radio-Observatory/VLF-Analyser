@echo off
cd /d "%~dp0"
start "" pythonw VLF_Analyser_V2.1.py %*
if errorlevel 1 python VLF_Analyser_V2.1.py %*
