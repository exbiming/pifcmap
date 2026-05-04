# Plant17 Species Names

`-s/--selected-species` restricts the cluster/function output to selected Plant17 reference species. It accepts three input forms:

- pIFCmap label
- scientific name
- UniProt official abbreviation

Multiple species are comma-separated, for example:

```bash
pifcmap -i my_idrs.fa -m idr -s ARATH,ORYSJ
pifcmap -i my_idrs.fa -m idr -s arath,osat_jap
pifcmap -i my_idrs.fa -m idr -s "Arabidopsis thaliana,Oryza sativa japonica group / subsp. japonica"
```

The current default reference is `plant17_v2026.04.23`. Only the 17 species below are valid for this reference.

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
| `osat_zs97` | Oryza sativa indica（ZS97） | `ORYSI` |
| `ppatens` | Physcomitrium patens | `PHYPA` |
| `sbicol` | Sorghum bicolor | `SORBI` |
| `slyc` | Solanum lycopersicum | `SOLLC` |
| `smoell` | Selaginella moellendorffii | `SELML` |
| `stub` | Solanum tuberosum | `SOLTU` |
| `taes` | Triticum aestivum | `WHEAT` |
| `zmays` | Zea mays | `MAIZE` |

In this Plant17 reference, `ORYSI` uniquely means `osat_zs97`. Other indica rice assemblies are not valid selected-species targets in this release.
