@echo off
rem Installs the packages VLF Analyser needs into the Python on this computer
cd /d "%~dp0"
python -m pip install -r requirements.txt
pause
