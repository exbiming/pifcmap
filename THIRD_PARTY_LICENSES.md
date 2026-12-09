# Third-Party Licenses

This repository includes third-party runtime components needed for the default
protein-mode workflow.

## MobiDB-lite

- Component: MobiDB-lite 4.0 runtime
- Upstream project: [MobiDB-lite](https://github.com/BioComputingUP/MobiDB-lite)
- License: GNU General Public License version 2
- Bundled path: [src/mobidb_lite/](src/mobidb_lite/)
- License file: [third_party/MobiDB-lite/LICENSE](third_party/MobiDB-lite/LICENSE)

pIFCmap invokes the bundled MobiDB-lite runtime to call IDRs from full-length
protein FASTA input. The bundled copy is integrated so users do not need to
install MobiDB-lite separately.
