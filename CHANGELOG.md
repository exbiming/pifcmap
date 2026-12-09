# Changelog

## 1.2.2 - 2026-09-07

- Plant17 now downloads over HTTPS and is verified by checksum. The run metadata identifies the reference used for each prediction.
- FASTA validation reports the affected record or line. The summary shows the best match among the reference groups displayed.
- The Linux x86-64 wheel supports Python 3.10 and 3.11. The December 2026 packaging update retains the same Plant17 reference and prediction models.

## 1.2.1 - 2026-05-20

- Separated software and reference releases and retained `plant17_v2026.04.23` as the default reference.

## 0.1.1 - 2026-05-05

- Added mutation mode, species aliases, and the `pifcmap -i ...` prediction entry point.

## 0.1.0 - 2026-04-24

- Introduced sequence prediction, reference management and pIFC assignment options.
