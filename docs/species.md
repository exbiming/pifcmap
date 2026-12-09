# Choose reference species

`-s` chooses the reference species to search for matching IDR groups, not the species your input must come from. Use a pIFCmap label, scientific name or UniProt code from the table. Separate multiple entries with commas and quote names that contain spaces. For example, to see separate matches from Arabidopsis and japonica rice:

```bash
pifcmap -i idrs.fa -m idr -s ARATH,ORYSJ -o arabidopsis_rice_results
```

In Plant17, the two rice entries are japonica (`ORYSJ`) and the indica accession ZS97 (`ORYSI`).

| pIFCmap label | Scientific name | UniProt official abbreviation |
| --- | --- | --- |
| `arath` | Arabidopsis thaliana | `ARATH` |
| `atrich` | Amborella trichopoda | `AMBTC` |
| `bdist` | Brachypodium distachyon | `BRADI` |
| `bnapus` | Brassica napus | `BRANA` |
| `gmax` | Glycine max | `SOYBN` |
| `hvulg` | Hordeum vulgare | `HORVU` |
| `mpoly` | Marchantia polymorpha | `MARPO` |
| `mtrunc` | Medicago truncatula | `MEDTR` |
| `osat_jap` | Oryza sativa japonica group / subsp. japonica | `ORYSJ` |
| `osat_zs97` | Oryza sativa indica (ZS97) | `ORYSI` |
| `ppatens` | Physcomitrium patens | `PHYPA` |
| `sbicol` | Sorghum bicolor | `SORBI` |
| `slyc` | Solanum lycopersicum | `SOLLC` |
| `smoell` | Selaginella moellendorffii | `SELML` |
| `stub` | Solanum tuberosum | `SOLTU` |
| `taes` | Triticum aestivum | `WHEAT` |
| `zmays` | Zea mays | `MAIZE` |
