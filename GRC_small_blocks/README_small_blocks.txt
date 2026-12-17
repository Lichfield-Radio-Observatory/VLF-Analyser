VLF Analyser V2.1_small_blocks  (17 December 2026)
Author: Andrew Thornett. Free software under the GNU AGPL-3.0, with no warranty.
Designed to run under Windows 10 and Windows 11.

VLF_Analyser_V2.1_small_blocks.grc holds the whole VLF Analyser program split into
118 numbered Embedded Python Blocks in 23 groups (one column per group), each doing
one job. The solid arrows are ordinary GNU Radio stream connections (byte
streams) that follow the logic of the program. Every arrow carries the 'program
image' (pieces x slot_bytes bytes; slot n holds piece n). Each block takes the
byte-by-byte maximum of its inputs, writes its own piece into its own slot and
sends the result on. The launcher at the end joins the 118 pieces in number order;
the control panel buttons start VLF Analyser and show how many pieces have arrived.
The flowgraph finishes by itself once the whole program has arrived.
The launcher checks the SHA-256 checksum of the joined program and of every piece:
the panel says whether the program is identical to the released V2.1 or which
blocks have been edited, and the program is checked to be valid Python first. If you edit a
block and it grows larger than slot_bytes, make that variable bigger.

Open it in GNU Radio Companion 3.10 (radioconda) and press Execute (F6).
Double-click a block and choose Open in Editor to read its part of the program.
The block "b00_read_me_first" lists every block. The manual (appendix) has a
picture of the flowgraph and a table of all the blocks.
