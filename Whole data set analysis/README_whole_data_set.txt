VLF Analyser V2.5 BETA - whole data set analysis (26 December 2026)

Runs VLF Analyser's own analysis on every day of every station of every receiver, with the GOES flare list
for each day, and writes CSV files (days, flares, sids, epoch) to a results folder.

1. Double-click "Run whole data set analysis.bat".
2. A window asks where your recordings are. Choose a folder for each receiver that you have, and leave the
   others empty. The folders inside it are searched too. If one folder holds the files of several receivers,
   choose it for each of them: every receiver takes only its own files.
3. Press Start. Many years of recordings take hours. The black window shows how far it is.

The folders are remembered for the next time. You can stop it (close the black window) and start it again
with the same folders: days that are finished are not repeated, and recordings added since are analysed.
Other folders, or another version of the program, get a results folder of their own (results_2, results_3 ...),
so that results are never mixed. The window says where the results go. Your recordings are only read.

Each day is analysed once. If a day's recording was not complete at that time, delete the results folder and
start again to have it analysed anew.

It uses Standalone\VLF_Analyser_V2.5.py (or a copy placed next to it) and the settings of the program,
such as the receiver's position. Needs Python 3 with numpy and matplotlib (as the Standalone edition).

BETA software - no warranty, no liability; see DISCLAIMER.txt. Problems: contact@astronomy.me.uk
