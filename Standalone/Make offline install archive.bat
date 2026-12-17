@echo off
cd /d "%~dp0"
rem Makes a ZIP with Python, every package and VLF Analyser, for a computer with no internet
python VLF_Analyser_V2.1.py --make-offline
if errorlevel 1 pause
