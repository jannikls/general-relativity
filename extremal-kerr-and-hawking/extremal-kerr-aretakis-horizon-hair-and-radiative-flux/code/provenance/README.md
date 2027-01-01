# Input history

The original 44-entry SHA-256 manifest has digest
b8bb46235d38df36c02aa7d820147e69d4a96115327d5e6095ffa3a184668b84.
All 44 entries were checked before the work. The ordered digest column in input-digests.tsv preserves the original inventory with location-neutral aliases. It identifies the source snapshot, including historical notes and logs. These are provenance identifiers and are not the public package manifest.

The validation changes were applied to a disposable copy. The change set has SHA-256
6c247777b27c56163dedb24940b424bf5c1eca1ef528e742d008a507809b56d0.
The resulting source digests are recorded in patched-digests.tsv. For public replay the scripts use neutral sample names, explicit worker counts and a portable local driver. The proof checker additionally enforces the name distribution and exact diagnostic counts. It uses neutral sequential mutation markers. The independent reductions, controls, figure generator and printed-value check are included alongside the core programs.

Only descriptive headers and worker settings changed in the six trace files. The control files keep the driver headers and numerical rows. Every original numerical row is unchanged. The hashes in rows.tsv cover the lines starting with a decimal digit, including their line endings. All rows were regenerated with the public settings. The input and release digests establish byte consistency. They are unsigned.
