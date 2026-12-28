# Inputs and change history for 28 December 2026

The [experiment register](SESSION-REGISTER.md) follows the science. This archive follows the frozen Git range [00f564f to 85a0925](https://github.com/clickbytes/ASAP/compare/00f564f...85a0925). It includes all 280 commits, including repairs, metadata checks, negative results and publication checkpoints. Documentation written after the session is outside that range.

The 546 changed paths comprise 117 iteration notes, 112 protocols, 123 analysis files, 123 result JSON files, 57 input records, the state manifest, ten documents under docs and three README files. The state manifest was updated repeatedly. The [claims](../claims/README.md), [sources](../sources/README.md) and [session log](SESSION-2026-12-28.md) explain the scope of what was published. External native data require separate access. Repository pins cover the recorded files and versions, with the [exact newline layouts](SESSION-REPLAY.md) needed by several byte checks.

## Input register

The last column names records whose protocol, iteration or linked program explicitly refers to that file. The 64-target Kepler roster is linked by its P-0066 identifier. A program may refer to a pin in a different execution mode. For the actual inputs of each run, consult its recorded command and output. Additional digests occur inside source, aggregates and the log. Each Git link points to the first recorded version in this session. Later changes are visible in the history below.

| Input manifest or roster | First commit | Related records |
|---|---|---|
| [act-offcenter-dipole-pins](../research/act-offcenter-dipole-pins.json) | [9a87dcd](https://github.com/clickbytes/ASAP/commit/9a87dcdbe987cb0ce9a96e3330a4870be6ce4489) | [I-0084](../iterations/I-0084.md) |
| [act-offset-distance-identifiability-pins](../research/act-offset-distance-identifiability-pins.json) | [44aa52f](https://github.com/clickbytes/ASAP/commit/44aa52f682d3252f2e78e5c92501e0cfcea70c07) | [I-0092](../iterations/I-0092.md) |
| [actinide-isotope-information-input-hashes](../research/actinide-isotope-information-input-hashes.json) | [a6e656a](https://github.com/clickbytes/ASAP/commit/a6e656a3725999754bc98ac586ec80da5d9b8aa9) | [I-0094](../iterations/I-0094.md) |
| [camels-astrid-aperture-hashes](../research/camels-astrid-aperture-hashes.json) | [e7e92f4](https://github.com/clickbytes/ASAP/commit/e7e92f421eaf7a6312a0a35c98188868de1c5199) | [I-0068](../iterations/I-0068.md) |
| [camels-astrid-availability-hashes](../research/camels-astrid-availability-hashes.json) | [3fc1f27](https://github.com/clickbytes/ASAP/commit/3fc1f2745bb144cb93b01a6dcbbe08f848069dbb) | [I-0043](../iterations/I-0043.md) · [I-0071](../iterations/I-0071.md) |
| [camels-astrid-calibration-hashes](../research/camels-astrid-calibration-hashes.json) | [a27ab41](https://github.com/clickbytes/ASAP/commit/a27ab413dbdc52d376283024e39866da45ca0b6d) | [I-0038](../iterations/I-0038.md) · [I-0089](../iterations/I-0089.md) |
| [camels-astrid-early-hashes](../research/camels-astrid-early-hashes.json) | [36f2d97](https://github.com/clickbytes/ASAP/commit/36f2d97a0325ca953be5cdfe507716bf0e04692a) | [I-0069](../iterations/I-0069.md) · [I-0085](../iterations/I-0085.md) · [I-0089](../iterations/I-0089.md) |
| [camels-astrid-input-hashes](../research/camels-astrid-input-hashes.json) | [2dc6c55](https://github.com/clickbytes/ASAP/commit/2dc6c55067d2c9850d532431dedef22db0a2c432) | [I-0030](../iterations/I-0030.md) · [I-0034](../iterations/I-0034.md) · [I-0038](../iterations/I-0038.md) |
| [camels-astrid-observation-noise-hashes](../research/camels-astrid-observation-noise-hashes.json) | [ea38d2b](https://github.com/clickbytes/ASAP/commit/ea38d2bceb17cfa6fb004d8b46817015986ce8da) | [I-0076](../iterations/I-0076.md) · [I-0077](../iterations/I-0077.md) |
| [camels-astrid-relaxation-hashes](../research/camels-astrid-relaxation-hashes.json) | [f8ea61c](https://github.com/clickbytes/ASAP/commit/f8ea61c7547dba4e3297e4c95e51453caf39a253) | [I-0065](../iterations/I-0065.md) · [I-0079](../iterations/I-0079.md) |
| [camels-astrid-two-part-hashes](../research/camels-astrid-two-part-hashes.json) | [ccf915d](https://github.com/clickbytes/ASAP/commit/ccf915d471fea29a575b6cc6e4bb4ca75df54520) | [I-0049](../iterations/I-0049.md) |
| [camels-butterfly-input-hashes](../research/camels-butterfly-input-hashes.json) | [20ef0d3](https://github.com/clickbytes/ASAP/commit/20ef0d3133dd7c0d94e3fc19db4c5f60704cf3ce) | [I-0109](../iterations/I-0109.md) |
| [camels-butterfly-particle-input-hashes](../research/camels-butterfly-particle-input-hashes.json) | [5611fdd](https://github.com/clickbytes/ASAP/commit/5611fdd91b90d05b4b02659ef98b5da9d20d5141) | [I-0122](../iterations/I-0122.md) |
| [camels-butterfly-support-input-hashes](../research/camels-butterfly-support-input-hashes.json) | [66351c5](https://github.com/clickbytes/ASAP/commit/66351c50ea92a7f0593e1d953f0174e95806a2de) | [I-0127](../iterations/I-0127.md) |
| [camels-cv-input-hashes](../research/camels-cv-input-hashes.json) | [90a5ca0](https://github.com/clickbytes/ASAP/commit/90a5ca0d8d23f3f865bf666e0ad559959eebe04b) | [I-0030](../iterations/I-0030.md) · [I-0034](../iterations/I-0034.md) · [I-0037](../iterations/I-0037.md) · [I-0038](../iterations/I-0038.md) · [I-0039](../iterations/I-0039.md) · [I-0043](../iterations/I-0043.md) · [I-0049](../iterations/I-0049.md) · [I-0065](../iterations/I-0065.md) · [I-0068](../iterations/I-0068.md) · [I-0077](../iterations/I-0077.md) · [I-0080](../iterations/I-0080.md) · [I-0085](../iterations/I-0085.md) · [I-0089](../iterations/I-0089.md) |
| [camels-midpoint-density-blend-input-hashes](../research/camels-midpoint-density-blend-input-hashes.json) | [bd7d497](https://github.com/clickbytes/ASAP/commit/bd7d497fa708cd868ddd4ff30b2b89b594ded84a) | [I-0117](../iterations/I-0117.md) |
| [camels-simba-aperture-hashes](../research/camels-simba-aperture-hashes.json) | [2890944](https://github.com/clickbytes/ASAP/commit/28909444d94228ce49dccbaa4bc939d13aba5c07) | [I-0080](../iterations/I-0080.md) |
| [camels-simba-depletion-scale-hashes](../research/camels-simba-depletion-scale-hashes.json) | [3d8429d](https://github.com/clickbytes/ASAP/commit/3d8429d57d54aee81f304b598fedef328d1b7648) | [I-0085](../iterations/I-0085.md) |
| [camels-simba-provenance-hashes](../research/camels-simba-provenance-hashes.json) | [939810a](https://github.com/clickbytes/ASAP/commit/939810ad5c1650e9b90d9ae7bff4757533319f8f) | [I-0072](../iterations/I-0072.md) |
| [camels-tng-departure-hashes](../research/camels-tng-departure-hashes.json) | [43d94cc](https://github.com/clickbytes/ASAP/commit/43d94cc75c8884fe4ea3a2bc2823ab6a3e97f04b) | [I-0039](../iterations/I-0039.md) · [I-0045](../iterations/I-0045.md) |
| [camels-tng-distribution-hashes](../research/camels-tng-distribution-hashes.json) | [bca4090](https://github.com/clickbytes/ASAP/commit/bca40901b25a665663021a0f5d2b5f94998be825) | [I-0037](../iterations/I-0037.md) |
| [camels-tng-midpoint-density-transport-input-hashes](../research/camels-tng-midpoint-density-transport-input-hashes.json) | [e027ac8](https://github.com/clickbytes/ASAP/commit/e027ac85147aa810acddc4b63c478ebf64dc3046) | [I-0119](../iterations/I-0119.md) |
| [camels-tng-parent-catalog-hashes](../research/camels-tng-parent-catalog-hashes.json) | [6856439](https://github.com/clickbytes/ASAP/commit/685643987c17f220564f77496e708328c4bdfd2d) | [I-0045](../iterations/I-0045.md) |
| [des-rise-decline-input-hashes](../research/des-rise-decline-input-hashes.json) | [ec388f4](https://github.com/clickbytes/ASAP/commit/ec388f4a35cf32b182c27a8c84fef826528a07b6) | [I-0107](../iterations/I-0107.md) |
| [des-shape-band-input-hashes](../research/des-shape-band-input-hashes.json) | [74d62cf](https://github.com/clickbytes/ASAP/commit/74d62cfc9962e7fae384529441aad98b4f0920dc) | [I-0108](../iterations/I-0108.md) |
| [des-shape-injection-input-hashes](../research/des-shape-injection-input-hashes.json) | [3b358f5](https://github.com/clickbytes/ASAP/commit/3b358f5c99fba10a4b1f4176bd2939fb33113f13) | [I-0118](../iterations/I-0118.md) |
| [des-sn5yr-width-input-hashes](../research/des-sn5yr-width-input-hashes.json) | [c9c561d](https://github.com/clickbytes/ASAP/commit/c9c561d61e650f7fcbcaf47b3ad71efd4bfe28fc) | [I-0047](../iterations/I-0047.md) · [I-0048](../iterations/I-0048.md) · [I-0078](../iterations/I-0078.md) |
| [desi-dr2-bao-input-hashes](../research/desi-dr2-bao-input-hashes.json) | [b011e9a](https://github.com/clickbytes/ASAP/commit/b011e9aba4a9ee02183a5235e45cdecfcc57fdb5) | [I-0050](../iterations/I-0050.md) · [I-0056](../iterations/I-0056.md) |
| [frb-electron-history-input-hashes](../research/frb-electron-history-input-hashes.json) | [8d8b518](https://github.com/clickbytes/ASAP/commit/8d8b518fbc7da0f34c0ff9bd1730961aa0cc8015) | [I-0103](../iterations/I-0103.md) |
| [gaia-iron-calcium-input-hashes](../research/gaia-iron-calcium-input-hashes.json) | [253cac7](https://github.com/clickbytes/ASAP/commit/253cac781b74d2b56a660bb76799f2b0663207e9) | [I-0113](../iterations/I-0113.md) |
| [gaia-rvs-chem-input-hashes](../research/gaia-rvs-chem-input-hashes.json) | [5f6be69](https://github.com/clickbytes/ASAP/commit/5f6be69e6d5b2a8989bf3cba78d3a033bcafbce8) | [I-0112](../iterations/I-0112.md) |
| [gaia-rvs-chemical-roster-pin](../research/gaia-rvs-chemical-roster-pin.json) | [b08cd09](https://github.com/clickbytes/ASAP/commit/b08cd09fd1dfdcf998882cc06a8154d4588f4b26) | [I-0112](../iterations/I-0112.md) |
| [galah-empirical-repeat-input-hashes](../research/galah-empirical-repeat-input-hashes.json) | [836c531](https://github.com/clickbytes/ASAP/commit/836c531f775078f3054f10d8c3a18ba8203ec031) | [I-0111](../iterations/I-0111.md) |
| [galah-repeat-chemical-tag-input-hashes](../research/galah-repeat-chemical-tag-input-hashes.json) | [8b057e2](https://github.com/clickbytes/ASAP/commit/8b057e252d86e84ef14f626ca60392a3e0c7b938) | [I-0097](../iterations/I-0097.md) |
| [jades-bright-line-baseline-input-hashes](../research/jades-bright-line-baseline-input-hashes.json) | [711a82a](https://github.com/clickbytes/ASAP/commit/711a82a5617326faa75242b101cf355a040371e4) | [I-0125](../iterations/I-0125.md) |
| [jades-dr4-paired-oxygen-input](../research/jades-dr4-paired-oxygen-input.json) | [260036b](https://github.com/clickbytes/ASAP/commit/260036b341d6d2653de150e37e4c862bcf0cfe34) | [I-0073](../iterations/I-0073.md) · [I-0100](../iterations/I-0100.md) |
| [jades-line-precision-input-hashes](../research/jades-line-precision-input-hashes.json) | [a04373a](https://github.com/clickbytes/ASAP/commit/a04373a63b8aca1b33c73c1162244552eebe2d95) | [I-0114](../iterations/I-0114.md) |
| [jades-masked-line-calibration-input-hashes](../research/jades-masked-line-calibration-input-hashes.json) | [8f7accb](https://github.com/clickbytes/ASAP/commit/8f7accbe3508d46a25cd626e57050409c591a908) | [I-0124](../iterations/I-0124.md) |
| [jades-masked-line-input-hashes](../research/jades-masked-line-input-hashes.json) | [1fe61f4](https://github.com/clickbytes/ASAP/commit/1fe61f4786726b0ad2a7ae4174ca17aec19d6392) | [I-0120](../iterations/I-0120.md) |
| [jades-masked-sulfur-input-hashes](../research/jades-masked-sulfur-input-hashes.json) | [25e2c12](https://github.com/clickbytes/ASAP/commit/25e2c12ca7cf8526f42ecf847e6b963d720b1ed1) | [I-0121](../iterations/I-0121.md) |
| [jades-oxygen-interval-input-hashes](../research/jades-oxygen-interval-input-hashes.json) | [6e18f1e](https://github.com/clickbytes/ASAP/commit/6e18f1e18cb14fb4ceeedbc13c96c14ae28fad6b) | [I-0102](../iterations/I-0102.md) |
| [jades-shaped-photoionization-input-hashes](../research/jades-shaped-photoionization-input-hashes.json) | [11b65ad](https://github.com/clickbytes/ASAP/commit/11b65adead4394be07ef0c92f74bf063885fb873) | [I-0101](../iterations/I-0101.md) |
| [jades-spectrum-neighbors-input-hashes](../research/jades-spectrum-neighbors-input-hashes.json) | [90b7e9b](https://github.com/clickbytes/ASAP/commit/90b7e9b68d976aa5cbddc8d8fc19ad745cf12feb) | [I-0126](../iterations/I-0126.md) |
| [kepler-matched-candidate-yield-hashes](../research/kepler-matched-candidate-yield-hashes.json) | [6d4440d](https://github.com/clickbytes/ASAP/commit/6d4440da03ff57f734d510541e3d9e4fd5d09dc9) | [I-0086](../iterations/I-0086.md) |
| [kepler-matched-candidate-yield-roster-pin](../research/kepler-matched-candidate-yield-roster-pin.json) | [ee3f7e3](https://github.com/clickbytes/ASAP/commit/ee3f7e3b3e960aff52210dab7d6d785ef61d7861) | [I-0086](../iterations/I-0086.md) · [I-0091](../iterations/I-0091.md) |
| [kepler-matched-injection-audit-hashes](../research/kepler-matched-injection-audit-hashes.json) | [1cc350f](https://github.com/clickbytes/ASAP/commit/1cc350f2927b0ccdc12b7ce49f50e09662bf92df) | [I-0091](../iterations/I-0091.md) |
| [kepler-native-visibility-roster](../research/kepler-native-visibility-roster.json) | [5c123ea](https://github.com/clickbytes/ASAP/commit/5c123eaeb3dd7185409745f031a9d1c237986ae8) | [I-0070](../iterations/I-0070.md) |
| [kepler-seismic-input-hashes](../research/kepler-seismic-input-hashes.json) | [97ba7ab](https://github.com/clickbytes/ASAP/commit/97ba7ab356ccf7fa4da8bebe85bd66ce274e570e) | [I-0046](../iterations/I-0046.md) |
| [kepler-selection-input-hashes](../research/kepler-selection-input-hashes.json) | [50f73fb](https://github.com/clickbytes/ASAP/commit/50f73fb65574e37ec1cd7303d1aab64a8cb48a51) | [I-0040](../iterations/I-0040.md) · [I-0091](../iterations/I-0091.md) |
| [kepler-visibility-input-hashes](../research/kepler-visibility-input-hashes.json) | [be9090d](https://github.com/clickbytes/ASAP/commit/be9090d0345a0f4882b1fdeb4dd522b9c0863070) | [I-0055](../iterations/I-0055.md) · [I-0070](../iterations/I-0070.md) · [I-0086](../iterations/I-0086.md) · [I-0091](../iterations/I-0091.md) |
| [nebula-bayes-hii-input-hashes](../research/nebula-bayes-hii-input-hashes.json) | [1dea4f4](https://github.com/clickbytes/ASAP/commit/1dea4f46a3d2600a25422958f803528b3763b5af) | [I-0093](../iterations/I-0093.md) · [I-0104](../iterations/I-0104.md) · [I-0115](../iterations/I-0115.md) · [I-0116](../iterations/I-0116.md) |
| [phangs-auroral-host-transfer-input-hashes](../research/phangs-auroral-host-transfer-input-hashes.json) | [febd6ea](https://github.com/clickbytes/ASAP/commit/febd6eabc57fa311e39b6b86ba4e73e2be2ece18) | [I-0098](../iterations/I-0098.md) · [I-0110](../iterations/I-0110.md) |
| [quasar-astrometric-drift-inputs](../research/quasar-astrometric-drift-inputs.json) | [9e130f3](https://github.com/clickbytes/ASAP/commit/9e130f3a16d0743963e4ca1c4b25d6f06744b6c0) | [I-0087](../iterations/I-0087.md) |
| [radial-thomson-extension-input-hashes](../research/radial-thomson-extension-input-hashes.json) | [21f0240](https://github.com/clickbytes/ASAP/commit/21f0240b4055c306ed1820c704d1809783958f6d) | [I-0099](../iterations/I-0099.md) |
| [radial-thomson-mixing-input-hashes](../research/radial-thomson-mixing-input-hashes.json) | [929a3d5](https://github.com/clickbytes/ASAP/commit/929a3d513320b7e31b02d38794e78a12d28844aa) | [I-0095](../iterations/I-0095.md) |
| [solar-fingerprint-cross-survey-hashes](../research/solar-fingerprint-cross-survey-hashes.json) | [7e77fa9](https://github.com/clickbytes/ASAP/commit/7e77fa9bfc355922b9286842ab4bdc0536f82d3a) | [I-0075](../iterations/I-0075.md) · [I-0105](../iterations/I-0105.md) · [I-0123](../iterations/I-0123.md) |
| [xcold-allsmog-input-hashes](../research/xcold-allsmog-input-hashes.json) | [005baa6](https://github.com/clickbytes/ASAP/commit/005baa603e372df4bbffe9a4258e7cc9afb2cad6) | [I-0082](../iterations/I-0082.md) |

## Commit chronology

Times are UTC commit timestamps on 28 December 2026. A timestamp marks a Git action. Runtime and the start or end of data access must be read from the execution record. The research window ran from 03:17:10 to 09:17:10 UTC. Final verification and publication continued after the window. Each commit opens its diff with exact changed files. The last column links protocol and iteration files touched by that commit, including subsequent edits.

### Hour 03 UTC

| Time | Diff | Recorded change | Records touched |
|---|---|---|---|
| 03:17:36 | [f5812d4](https://github.com/clickbytes/ASAP/commit/f5812d4870865501ccdb0ef2cea4e8d4f9f9e76d) | Freeze the synthetic isotope inventory forecast protocol | [P-0012](../protocols/P-0012.md) |
| 03:18:20 | [8621aee](https://github.com/clickbytes/ASAP/commit/8621aee6989789888d901f6531cb5c7cd8ae5c23) | Record conditional isotope inventory forecast results | [I-0011](../iterations/I-0011.md) |
| 03:27:42 | [407a4e7](https://github.com/clickbytes/ASAP/commit/407a4e7233bf4aa50c20aec09227db15394bf869) | Document exploratory distance and population identifiability controls | [I-0012](../iterations/I-0012.md) |
| 03:29:48 | [33d2899](https://github.com/clickbytes/ASAP/commit/33d2899f31d7064bb6b69775d235a2c8a82c5f2f) | Freeze the model spectra population pairing comparison | [P-0013](../protocols/P-0013.md) |
| 03:31:15 | [0f4c5ec](https://github.com/clickbytes/ASAP/commit/0f4c5ec72ed2c174e6d8296f4b966c819facfac9) | Record synthetic clock precision and dust ambiguity | [I-0013](../iterations/I-0013.md) |
| 03:37:38 | [9d88940](https://github.com/clickbytes/ASAP/commit/9d8894035305334b049ecd6d42ae3eb7328bed6a) | Freeze the age metallicity redistribution mode test | [P-0014](../protocols/P-0014.md) |
| 03:38:25 | [231e96d](https://github.com/clickbytes/ASAP/commit/231e96dae15b63ffe925e3fb0dec2735ac889d3b) | Freeze the Pantheon directional residual screen | [P-0015](../protocols/P-0015.md) |
| 03:40:35 | [9312dd8](https://github.com/clickbytes/ASAP/commit/9312dd84cb55099f86574dcfeb9c20f5b525236b) | Freeze the reviewed stellar spectra comparison implementation | — |
| 03:41:00 | [07c762d](https://github.com/clickbytes/ASAP/commit/07c762d0d29f14dd55445a1e25372c5b00c97763) | Freeze reviewed full covariance directional screen | — |
| 03:42:04 | [7a533c0](https://github.com/clickbytes/ASAP/commit/7a533c01f599d3a80fba843d4531f162983899db) | Publish stellar model contrast and Pantheon residual screen | [I-0014](../iterations/I-0014.md) |
| 03:44:44 | [56f1168](https://github.com/clickbytes/ASAP/commit/56f11681c6c385796d23b3a5618bc208e0ff59c7) | Freeze central relativistic light cone verification | [P-0016](../protocols/P-0016.md) |
| 03:46:35 | [19a8492](https://github.com/clickbytes/ASAP/commit/19a84923a1d877a3bee599fe62a67dd09de2c4c5) | Freeze reviewed stellar redistribution implementation | — |
| 03:47:34 | [a036fc4](https://github.com/clickbytes/ASAP/commit/a036fc43615caa5874b4a827b7356058e49c237e) | Publish strongest and weakest stellar redistribution modes | [I-0015](../iterations/I-0015.md) |
| 03:49:40 | [fdc9b50](https://github.com/clickbytes/ASAP/commit/fdc9b509cce840e5afc88f76ad68f262f26b9d85) | Freeze the resolved measurement comparison for a weak spectral mode | [P-0017](../protocols/P-0017.md) |
| 03:50:49 | [ac984a1](https://github.com/clickbytes/ASAP/commit/ac984a16d6594b871d11e75320754bddaa39bc74) | Freeze axial light cone and optics verification | [P-0018](../protocols/P-0018.md) |
| 03:51:03 | [d554b2c](https://github.com/clickbytes/ASAP/commit/d554b2c0d34954311e03073eb190f61d30e3c665) | Record the gas inventory and inflow forecast control | [I-0016](../iterations/I-0016.md) |
| 03:54:26 | [3c990b9](https://github.com/clickbytes/ASAP/commit/3c990b96579e6026ecad23827a9a896f0c7de78d) | Freeze reviewed central LTB solver | — |
| 03:55:28 | [c50bf08](https://github.com/clickbytes/ASAP/commit/c50bf081fbfb1d0503d028f3c6eadd34b49a5504) | Publish validated central light cone and endpoint recovery | [I-0017](../iterations/I-0017.md) |
| 03:56:38 | [d248add](https://github.com/clickbytes/ASAP/commit/d248add2027f458220c19a89ac095c19f0fb70df) | Freeze reviewed axial LTB optics implementation | — |
| 03:58:02 | [1c4879d](https://github.com/clickbytes/ASAP/commit/1c4879de001bfebc14c3529a473af6d565de5778) | Publish axial distance control and freeze resolved sampling code | [I-0018](../iterations/I-0018.md) |
| 03:59:41 | [9c84d13](https://github.com/clickbytes/ASAP/commit/9c84d13114b1a7b4977512d282730d1767ef7362) | Freeze the independent stellar synthesis transfer check | [P-0019](../protocols/P-0019.md) |

### Hour 04 UTC

| Time | Diff | Recorded change | Records touched |
|---|---|---|---|
| 04:00:36 | [e48943d](https://github.com/clickbytes/ASAP/commit/e48943d0b7c2b945c9a17e48635142bc64c8c8b6) | Freeze the off-axis light cone and angular optics comparison | [P-0020](../protocols/P-0020.md) |
| 04:01:03 | [1b1b477](https://github.com/clickbytes/ASAP/commit/1b1b47758736c17236dee9a6424c395a61214d47) | Publish resolved sampling comparison for the weak stellar mode | [I-0019](../iterations/I-0019.md) |
| 04:03:04 | [73f30fb](https://github.com/clickbytes/ASAP/commit/73f30fbb42545db0208c549ea57139253a0d1280) | Freeze the spatial stellar catalogue fingerprint pilot | [P-0021](../protocols/P-0021.md) |
| 04:07:34 | [d502406](https://github.com/clickbytes/ASAP/commit/d5024067634851eb43c1fd4aa19cefc95a222afa) | Freeze reviewed synthesis family transfer and update research navigation | — |
| 04:08:56 | [1f3ff61](https://github.com/clickbytes/ASAP/commit/1f3ff613ce90a495a487243aa4d254a9d8f918c1) | Publish stellar redistribution transfer to alpha-MC | [I-0020](../iterations/I-0020.md) |
| 04:12:38 | [5dd8b45](https://github.com/clickbytes/ASAP/commit/5dd8b452876bab9d2dc0663ddb580c49b3c246ea) | Freeze reviewed off-axis ray and angular optics implementation | — |
| 04:13:28 | [d398374](https://github.com/clickbytes/ASAP/commit/d398374414cf60f7d5cd52389d12f5821568818e) | Freeze survey sensitivity test for the LTB model template | [P-0022](../protocols/P-0022.md) |
| 04:14:02 | [01cab86](https://github.com/clickbytes/ASAP/commit/01cab86be3a823de6a9c2a10ea1d387d72db917c) | Publish validated off-axis angular distance fixture | [I-0021](../iterations/I-0021.md) |
| 04:14:17 | [18b3bf3](https://github.com/clickbytes/ASAP/commit/18b3bf30ff84cdd0e59282cce3418aedb326d40e) | Freeze reviewed GALAH leave-octant-out implementation | — |
| 04:15:49 | [2a06fd0](https://github.com/clickbytes/ASAP/commit/2a06fd07fb09ac1c544839fb45eb5e14edf5d9c4) | Publish survey-conditioned GALAH fingerprint loss comparison | [I-0022](../iterations/I-0022.md) |
| 04:18:02 | [da49e9c](https://github.com/clickbytes/ASAP/commit/da49e9c265e8828745181cdf3439635c2e4b8048) | Freeze simultaneous bang curvature light cone control | [P-0023](../protocols/P-0023.md) |
| 04:19:45 | [eb4569d](https://github.com/clickbytes/ASAP/commit/eb4569d14c6af0ab4f1cb4bd89596c0a99b271d8) | Publish catalogue flag sensitivity without altering the frozen test | [I-0023](../iterations/I-0023.md) |
| 04:20:13 | [befacf1](https://github.com/clickbytes/ASAP/commit/befacf1aed92dff0dbba3770f18848541839e6a8) | Freeze reviewed simultaneous bang solver implementation | — |
| 04:21:58 | [de17e82](https://github.com/clickbytes/ASAP/commit/de17e8266186fae8660c79f62f2c65213da0e3c7) | Freeze evaluated nuclear inputs and clock precision check | [P-0024](../protocols/P-0024.md) |
| 04:22:11 | [441539b](https://github.com/clickbytes/ASAP/commit/441539bd7d147930066a08d94ccdcbb91ee52a05) | Publish curvature light cone and redshift-shape comparison | [I-0024](../iterations/I-0024.md) |
| 04:23:01 | [1be2e31](https://github.com/clickbytes/ASAP/commit/1be2e31af97acc87952cf41c501754873caaaabf) | Freeze reviewed outcome-free distance sensitivity implementation | — |
| 04:24:29 | [1b68165](https://github.com/clickbytes/ASAP/commit/1b68165d1bd2355ff8a1e7cdb186a912d3f871b4) | Publish survey power for the fixed displaced-observer model | [I-0025](../iterations/I-0025.md) |
| 04:24:48 | [879b1f6](https://github.com/clickbytes/ASAP/commit/879b1f6df0ed4be4d339a96cf69375d432b39572) | Freeze the angular extension of the simultaneous bang fixture | [P-0025](../protocols/P-0025.md) |
| 04:26:59 | [aac9088](https://github.com/clickbytes/ASAP/commit/aac908853217460a1eec303e90817bdbba13db3a) | Publish direct CO spread at matched oxygen and galaxy properties | [I-0026](../iterations/I-0026.md) |
| 04:32:27 | [8f4ec6a](https://github.com/clickbytes/ASAP/commit/8f4ec6a30a2fca1e49f256a75551b3db95891e82) | Freeze the known-lineage gas abundance forecast benchmark | [P-0026](../protocols/P-0026.md) |
| 04:33:37 | [156ebee](https://github.com/clickbytes/ASAP/commit/156ebeec7493b19c51935769b11811c534ce0128) | Clarify the areal derivative in the angular geodesic term | [P-0025](../protocols/P-0025.md) |
| 04:35:31 | [6c1edfc](https://github.com/clickbytes/ASAP/commit/6c1edfc4ec222694bd49607a01b62a27904c03b5) | Freeze the reviewed curvature off-axis implementation | — |
| 04:37:02 | [6cf2a3a](https://github.com/clickbytes/ASAP/commit/6cf2a3a5b9d1746f35c285cba87426baaf8d5084) | Freeze reviewed evaluated nuclear data parser | — |
| 04:39:34 | [90a5ca0](https://github.com/clickbytes/ASAP/commit/90a5ca0d8d23f3f865bf666e0ad559959eebe04b) | Freeze reviewed CAMELS forecasting code and source hashes | — |
| 04:40:56 | [1a20ad4](https://github.com/clickbytes/ASAP/commit/1a20ad41a2106b8cee1e440bf9a0a80f4ec60c6e) | Publish isotope precision, alternate geometry and tracked descendant results | [I-0027](../iterations/I-0027.md) · [I-0028](../iterations/I-0028.md) · [I-0029](../iterations/I-0029.md) · [I-0030](../iterations/I-0030.md) |
| 04:42:17 | [c6f3cb6](https://github.com/clickbytes/ASAP/commit/c6f3cb641e9214daa069a54acbc5dc7a52b3ea29) | Freeze descendant forecast transfer to a second simulation family | [P-0027](../protocols/P-0027.md) |
| 04:42:41 | [bd22df5](https://github.com/clickbytes/ASAP/commit/bd22df5be353876cad8ef54a26b9574de685f325) | Freeze survey comparison of two radial histories | [P-0028](../protocols/P-0028.md) |
| 04:43:37 | [14b96c9](https://github.com/clickbytes/ASAP/commit/14b96c97d76994412dcdb073b6e712effa6f6957) | Freeze the emission time and isotope ratio scale comparison | [P-0029](../protocols/P-0029.md) |
| 04:47:01 | [415ad99](https://github.com/clickbytes/ASAP/commit/415ad99f7bd8df7a1dcf5e5c4677dca92bb3b935) | Quantify emission time and closed isotope cohort evolution | [I-0031](../iterations/I-0031.md) |
| 04:47:43 | [066a967](https://github.com/clickbytes/ASAP/commit/066a9675b6ffe4bab18c06b4e3d8507ac144eb7c) | Freeze stable-reference test for mixed preparation ages | [P-0030](../protocols/P-0030.md) |
| 04:49:14 | [92317e2](https://github.com/clickbytes/ASAP/commit/92317e22b0a3c6c6cd042681b7534b94e893aca6) | Freeze reviewed outcome-free radial profile comparison code | — |
| 04:49:37 | [b73f74c](https://github.com/clickbytes/ASAP/commit/b73f74cb5c2ca6eec16d1310f8ac21ef82754d98) | Apply frozen submatrix symmetry check to used covariance rows | — |
| 04:50:34 | [2dc6c55](https://github.com/clickbytes/ASAP/commit/2dc6c55067d2c9850d532431dedef22db0a2c432) | Freeze reviewed Astrid transfer code and file digests | — |
| 04:52:38 | [631b43f](https://github.com/clickbytes/ASAP/commit/631b43ff6a1c794b4836ad8045d234270f095ad2) | Freeze distributional forecast test on untouched TNG volumes | [P-0031](../protocols/P-0031.md) |
| 04:53:17 | [493903a](https://github.com/clickbytes/ASAP/commit/493903ad841f51003d2a288dca32a0fec8995cc2) | Publish clock mixture bound and failed radial and Astrid transport gates | [I-0032](../iterations/I-0032.md) · [I-0033](../iterations/I-0033.md) · [I-0034](../iterations/I-0034.md) |
| 04:54:07 | [40dc5da](https://github.com/clickbytes/ASAP/commit/40dc5da3dfea941d50c295cfecb78b5af86fbe3d) | Freeze fixed-worldline redshift drift in radial geometries | [P-0033](../protocols/P-0033.md) |
| 04:56:08 | [8c1ac97](https://github.com/clickbytes/ASAP/commit/8c1ac97f44d2ba3f77ea91af7b5b2277aeab34c8) | Freeze early matter-era consistency gate for radial fixtures | [P-0035](../protocols/P-0035.md) |
| 04:57:43 | [99e36f8](https://github.com/clickbytes/ASAP/commit/99e36f8ebf4f80dd1d3f9d04f859b64d90761f25) | Freeze Astrid calibration and ranking test on separate volumes | [P-0032](../protocols/P-0032.md) |
| 04:58:52 | [e306f39](https://github.com/clickbytes/ASAP/commit/e306f393c9a4e071d017749c608251b0f5f789e7) | Freeze Kepler injected-transit control for the Solar-like proxy | [P-0034](../protocols/P-0034.md) |
| 04:59:19 | [bca4090](https://github.com/clickbytes/ASAP/commit/bca40901b25a665663021a0f5d2b5f94998be825) | Freeze reviewed TNG distributional forecast implementation | — |

### Hour 05 UTC

| Time | Diff | Recorded change | Records touched |
|---|---|---|---|
| 05:00:42 | [3749587](https://github.com/clickbytes/ASAP/commit/3749587bdb1af211e6334b23c998ec5d3c9103c2) | Freeze departure-population observable descendant benchmark | [P-0036](../protocols/P-0036.md) |
| 05:02:25 | [43d94cc](https://github.com/clickbytes/ASAP/commit/43d94cc75c8884fe4ea3a2bc2823ab6a3e97f04b) | Freeze forward ancestry availability fixtures and source hashes | — |
| 05:04:22 | [a28ea1f](https://github.com/clickbytes/ASAP/commit/a28ea1fa52738f6dac7720358011141fe5b5c244) | Freeze paired doublet repeatability across SDSS and DESI | [P-0037](../protocols/P-0037.md) |
| 05:06:59 | [a27ab41](https://github.com/clickbytes/ASAP/commit/a27ab413dbdc52d376283024e39866da45ca0b6d) | Freeze reviewed Astrid calibration and rank analysis | — |
| 05:08:26 | [50f73fb](https://github.com/clickbytes/ASAP/commit/50f73fb65574e37ec1cd7303d1aab64a8cb48a51) | Freeze reviewed Kepler injection selection implementation and hashes | — |
| 05:09:01 | [e16a866](https://github.com/clickbytes/ASAP/commit/e16a86676f1da6ad4c957cc8a1bdfaa3c14e3e31) | Parse effective Kepler transit counts as released without changing the gate | [P-0034](../protocols/P-0034.md) |
| 05:10:37 | [ceefae5](https://github.com/clickbytes/ASAP/commit/ceefae51f6e86aa1c4de794c1b996712272ab76e) | Publish follow-up drift, simulated ancestry and Kepler selection results | [I-0035](../iterations/I-0035.md) · [I-0036](../iterations/I-0036.md) · [I-0037](../iterations/I-0037.md) · [I-0038](../iterations/I-0038.md) · [I-0039](../iterations/I-0039.md) · [I-0040](../iterations/I-0040.md) |
| 05:11:48 | [4536e9b](https://github.com/clickbytes/ASAP/commit/4536e9b4077c3b4f8ac55af87d7432e68b261673) | Freeze joint radial drift and proper-time expansion diagnostic | [P-0038](../protocols/P-0038.md) |
| 05:15:17 | [28f2518](https://github.com/clickbytes/ASAP/commit/28f251803514a997b998ad2f35f241a3b6b0b803) | Freeze transport and ablation test for descendant availability | [P-0039](../protocols/P-0039.md) |
| 05:15:58 | [bf5dc0a](https://github.com/clickbytes/ASAP/commit/bf5dc0af5eb12130193153e7cc9f5a4b1bca77e8) | Freeze reviewed paired spectrograph measurement pipeline | — |
| 05:16:43 | [dd30cec](https://github.com/clickbytes/ASAP/commit/dd30cecfbb8618f2a93d040589019418d842e6a2) | Freeze full group-catalogue coverage audit for tracked departures | [P-0040](../protocols/P-0040.md) |
| 05:17:52 | [8e4eb42](https://github.com/clickbytes/ASAP/commit/8e4eb42aafca9fbbc93b9a517d48c929439f240b) | Publish joint clock and drift formation-delay diagnostic | [I-0041](../iterations/I-0041.md) · [P-0038](../protocols/P-0038.md) |
| 05:18:32 | [f0adedc](https://github.com/clickbytes/ASAP/commit/f0adedc7d6806cf418220da55e1f92f2273cb2cc) | Freeze native DESI range-based fallback before paired pixel access | [P-0037](../protocols/P-0037.md) |
| 05:19:25 | [b34ba93](https://github.com/clickbytes/ASAP/commit/b34ba93ef6f4937479fa80e7f783a6986c2ca38f) | Freeze multi-doublet wavelength calibration information test | [P-0041](../protocols/P-0041.md) |
| 05:22:08 | [3fc1f27](https://github.com/clickbytes/ASAP/commit/3fc1f2745bb144cb93b01a6dcbbe08f848069dbb) | Freeze reviewed availability transfer implementation and archived inputs | — |
| 05:22:23 | [2429a4c](https://github.com/clickbytes/ASAP/commit/2429a4c95a1e6bd10634c4de26a6525bc636a0dd) | Include unchanged calibration digests in availability replay manifest | — |
| 05:23:08 | [99b1071](https://github.com/clickbytes/ASAP/commit/99b1071b93af2a117e24a34ed11a200cbec04897) | Freeze direct seismic cross-spectrograph fingerprint test | [P-0042](../protocols/P-0042.md) |
| 05:24:39 | [2806887](https://github.com/clickbytes/ASAP/commit/28068873452db911ac95b607b516d9b724dead06) | Freeze joint missing-label and oxygen predictive density benchmark | [P-0043](../protocols/P-0043.md) |
| 05:27:02 | [0ba4156](https://github.com/clickbytes/ASAP/commit/0ba41569fbb3ebb841dbd41bc55fbc2c0a0506f5) | Freeze covariance-only drift and chronometer sensitivity design | [P-0044](../protocols/P-0044.md) |
| 05:29:02 | [da9c3b8](https://github.com/clickbytes/ASAP/commit/da9c3b843ffaf554100890b57c5dfee13cd8ed8e) | Freeze geometric BAO ruler transport and covariance projection | [P-0045](../protocols/P-0045.md) |
| 05:29:16 | [6856439](https://github.com/clickbytes/ASAP/commit/685643987c17f220564f77496e708328c4bdfd2d) | Freeze reviewed parent-catalogue join and its six source digests | — |
| 05:30:22 | [d250397](https://github.com/clickbytes/ASAP/commit/d250397e1c3a97da6559a4ed7b617b1855f2c353) | Publish calibration, drift precision and full departure coverage evidence | [I-0042](../iterations/I-0042.md) · [I-0043](../iterations/I-0043.md) · [I-0044](../iterations/I-0044.md) · [I-0045](../iterations/I-0045.md) |
| 05:32:06 | [97ba7ab](https://github.com/clickbytes/ASAP/commit/97ba7ab356ccf7fa4da8bebe85bd66ce274e570e) | Freeze native DESI retrieval and cross-survey seismic scoring before outcomes | — |
| 05:32:43 | [e0fea20](https://github.com/clickbytes/ASAP/commit/e0fea2039829180ee69e7b2b000074f4861c2728) | Freeze held-field supernova observer-time width test | [P-0046](../protocols/P-0046.md) |
| 05:35:05 | [c9c561d](https://github.com/clickbytes/ASAP/commit/c9c561d61e650f7fcbcaf47b3ad71efd4bfe28fc) | Freeze DES observer-frame analysis and archived photometry digests | — |
| 05:35:36 | [53cd6a1](https://github.com/clickbytes/ASAP/commit/53cd6a18df18bdf0bdcfeb3b2c89f0d1cccc1fa0) | Normalize DES release filter labels without changing treatment | [P-0046](../protocols/P-0046.md) |
| 05:36:46 | [d0b5495](https://github.com/clickbytes/ASAP/commit/d0b54951cf9d8ed4d81bdfecb87f006a2eda6cb4) | Freeze paired cadence and noise injections for the DES width control | [P-0047](../protocols/P-0047.md) |
| 05:37:48 | [1c0b6df](https://github.com/clickbytes/ASAP/commit/1c0b6df2f33d772157728624c18ed5a8c5dd35fc) | Freeze DES cadence injection code before controlled trials | — |
| 05:39:47 | [6252e59](https://github.com/clickbytes/ASAP/commit/6252e59e3c6a13389386b9052864a90f6ab286ac) | Retry transient DESI metadata capacity failures with bounded batches | — |
| 05:41:07 | [ccf915d](https://github.com/clickbytes/ASAP/commit/ccf915d471fea29a575b6cc6e4bb4ca75df54520) | Freeze independently reviewed two-part forecast and input digests | — |
| 05:41:39 | [b011e9a](https://github.com/clickbytes/ASAP/commit/b011e9aba4a9ee02183a5235e45cdecfcc57fdb5) | Freeze reviewed BAO transport code and record metadata exposure | [P-0045](../protocols/P-0045.md) |
| 05:42:17 | [e850c0f](https://github.com/clickbytes/ASAP/commit/e850c0f8aa0d68e14f6023caf6f375a6f2e193a3) | Freeze target-level visibility audit for hypothetical small planets | [P-0048](../protocols/P-0048.md) |
| 05:45:20 | [7ae57d5](https://github.com/clickbytes/ASAP/commit/7ae57d5363be0771ab3e271f5183b7bcc21e0bf0) | Record five cadence, chemistry, forecast and ruler results | [I-0046](../iterations/I-0046.md) · [I-0047](../iterations/I-0047.md) · [I-0048](../iterations/I-0048.md) · [I-0049](../iterations/I-0049.md) · [I-0050](../iterations/I-0050.md) |
| 05:45:44 | [7357bd7](https://github.com/clickbytes/ASAP/commit/7357bd7204dd96ab48fb659d2a5b1b5988d87595) | Freeze joint BAO and supernova shared-density design | [P-0049](../protocols/P-0049.md) |
| 05:47:21 | [8b44984](https://github.com/clickbytes/ASAP/commit/8b449844cc2c5278a783dd702565bc4530f9d1b8) | Freeze local chemical clock transport across Galactic radii | [P-0050](../protocols/P-0050.md) |
| 05:48:17 | [43e9aa7](https://github.com/clickbytes/ASAP/commit/43e9aa752125de4df397783bef55a815b3b4401f) | Freeze cluster transport implementation before archive score | — |
| 05:50:23 | [3782e74](https://github.com/clickbytes/ASAP/commit/3782e746518f6831187808c5824338266008e003) | Freeze identical-past causal reach design | [P-0051](../protocols/P-0051.md) |
| 05:50:36 | [22d8198](https://github.com/clickbytes/ASAP/commit/22d81986ea4876f017f3dc4c4a173156c701f107) | Record blocked cross-instrument and radial cluster transfers | [I-0051](../iterations/I-0051.md) · [I-0052](../iterations/I-0052.md) |
| 05:51:40 | [e922f0b](https://github.com/clickbytes/ASAP/commit/e922f0bcc607aadaa8069f675d0f30c1fb99a77c) | Freeze identical-past causal reach implementation | — |
| 05:51:58 | [be9090d](https://github.com/clickbytes/ASAP/commit/be9090d0345a0f4882b1fdeb4dd522b9c0863070) | Freeze Kepler visibility code and stellar input digests | — |
| 05:53:38 | [5ed5588](https://github.com/clickbytes/ASAP/commit/5ed558815c561f2feb862465354ce981240d48c8) | Freeze closed-cohort daughter-budget sensitivity | [P-0052](../protocols/P-0052.md) |
| 05:54:16 | [a1add57](https://github.com/clickbytes/ASAP/commit/a1add57d852378b88374f7827d92d49f39c67d59) | Freeze closed-cohort lead budget implementation | — |
| 05:55:43 | [e825ec5](https://github.com/clickbytes/ASAP/commit/e825ec5cec0829361204ebb2bbbb0c531e360e23) | Freeze shared-density covariance projection code | — |
| 05:56:36 | [19fa1c5](https://github.com/clickbytes/ASAP/commit/19fa1c51331fe55a018c6434555a4410a38c2a73) | Freeze remote radiation dipole geometry control | [P-0053](../protocols/P-0053.md) |
| 05:57:44 | [8e569d8](https://github.com/clickbytes/ASAP/commit/8e569d8516e345f5c60a4510b2db738cde9111b2) | Freeze identical-host redshift aperture replay | [P-0054](../protocols/P-0054.md) |
| 05:58:35 | [ddbbda0](https://github.com/clickbytes/ASAP/commit/ddbbda0b48ccb17b8751d48d6617435777dd2196) | Publish causal reach, lead budget, Kepler and joint distance records | [I-0053](../iterations/I-0053.md) · [I-0054](../iterations/I-0054.md) · [I-0055](../iterations/I-0055.md) · [I-0056](../iterations/I-0056.md) |
| 05:59:52 | [066c397](https://github.com/clickbytes/ASAP/commit/066c3973ce7393b3cd277c773cf2430dc9882fb4) | Freeze cluster chemistry calibration transfer across surveys | [P-0055](../protocols/P-0055.md) |

### Hour 06 UTC

| Time | Diff | Recorded change | Records touched |
|---|---|---|---|
| 06:01:02 | [4d1bedd](https://github.com/clickbytes/ASAP/commit/4d1beddf06e4369bea81b00dbe2e1269d8312ff3) | Freeze cluster survey calibration and held-out evaluation | — |
| 06:02:20 | [34f3863](https://github.com/clickbytes/ASAP/commit/34f38630a7276676bd40d3ccc8e5e9f6ccbab158) | Freeze third-instrument cluster chemistry transport test | [P-0056](../protocols/P-0056.md) |
| 06:05:14 | [7f20a1f](https://github.com/clickbytes/ASAP/commit/7f20a1fc547576a05962b43e23db1057fb79a43a) | Freeze third-instrument cluster selection and scoring code | — |
| 06:05:48 | [7cacffe](https://github.com/clickbytes/ASAP/commit/7cacffeb697a0bae3874a431c233c34714048a6a) | Freeze remote dipole ray integration before curvature run | — |
| 06:06:36 | [1ae703e](https://github.com/clickbytes/ASAP/commit/1ae703e6b82b2106a053399e0b0183d9d5bbdea3) | Freeze redshift aperture replay and provenance checks | — |
| 06:07:21 | [af3ddc7](https://github.com/clickbytes/ASAP/commit/af3ddc728bfd225ac6e2ee72798831c20cc9a5f1) | Freeze exact prospective doublet repeatability precision design | [P-0057](../protocols/P-0057.md) |
| 06:08:09 | [dde28d7](https://github.com/clickbytes/ASAP/commit/dde28d7543a8b808ae082f501d662373757f30d7) | Freeze repeatability interval power and clustering sensitivity code | — |
| 06:09:39 | [30c2e40](https://github.com/clickbytes/ASAP/commit/30c2e40cf4685fd10e3b141c81bb076f8e7f4a18) | Freeze depletion-time oxygen forecast on fresh Astrid volumes | [P-0058](../protocols/P-0058.md) |
| 06:10:26 | [13eef8d](https://github.com/clickbytes/ASAP/commit/13eef8d6afcb87cb8ac386dc854e837964b9488a) | Freeze q-blind strong-line overlap support census | [P-0059](../protocols/P-0059.md) |
| 06:11:17 | [24726ba](https://github.com/clickbytes/ASAP/commit/24726ba0e94b0e556079fc7dc03101c935cf5744) | Freeze pairwise SZ response to the central curvature dipole | [P-0060](../protocols/P-0060.md) |
| 06:14:03 | [86ac398](https://github.com/clickbytes/ASAP/commit/86ac3986af4c6b1c3013ee397bfe46a743f97ff6) | Publish instrument transport, aperture and remote dipole results | [I-0057](../iterations/I-0057.md) · [I-0058](../iterations/I-0058.md) · [I-0059](../iterations/I-0059.md) · [I-0060](../iterations/I-0060.md) · [I-0061](../iterations/I-0061.md) |
| 06:14:16 | [bdbc064](https://github.com/clickbytes/ASAP/commit/bdbc064f97b65efb603e799d3d4825a1b637ac9e) | Freeze pairwise SZ operator and covariance propagation | — |
| 06:15:22 | [8c54473](https://github.com/clickbytes/ASAP/commit/8c5447346386a616a55d88e54fcd8ef1ef8dd41f) | Freeze off-center remote radiation dipole map | [P-0061](../protocols/P-0061.md) |
| 06:16:22 | [ae64243](https://github.com/clickbytes/ASAP/commit/ae642434b9ce5d41f145e17912d45eba37fea7ac) | Freeze isotope mixture age bounds with production sensitivity | [P-0062](../protocols/P-0062.md) |
| 06:17:42 | [0dd6685](https://github.com/clickbytes/ASAP/commit/0dd668505c78fde1377799e4f578643c6ff3eeda) | Freeze isotope mixture linear programs before retrospective computation | — |
| 06:18:00 | [4c7a63e](https://github.com/clickbytes/ASAP/commit/4c7a63ed8ed07e0f439e3c8fac0d64510ff1697f) | Serialize mixture feasibility as a native JSON boolean | — |
| 06:19:32 | [64330d4](https://github.com/clickbytes/ASAP/commit/64330d491d166b35188fd8a477d85ba051aea751) | Freeze direct cluster bulk-velocity fixture comparison | [P-0063](../protocols/P-0063.md) |
| 06:21:17 | [38f596d](https://github.com/clickbytes/ASAP/commit/38f596d916cb04789b78911d4f6729d89dbfff23) | Freeze individual cluster velocity calculation and publication input digests | — |
| 06:21:37 | [f8ea61c](https://github.com/clickbytes/ASAP/commit/f8ea61c7547dba4e3297e4c95e51453caf39a253) | Freeze depletion relaxation code and fresh simulation archive digests | — |
| 06:22:33 | [55c6874](https://github.com/clickbytes/ASAP/commit/55c6874f6dbac7d49d8b9bd7ee689552a4554d19) | Freeze MaNGA aperture transfer and fitted gas comparison | [P-0064](../protocols/P-0064.md) |
| 06:22:42 | [1433c05](https://github.com/clickbytes/ASAP/commit/1433c0533ce4f29520fa644a1cac90984b04a378) | Clarify the MaNGA native map support minimum before retrieval | [P-0064](../protocols/P-0064.md) |
| 06:24:01 | [ab11e9a](https://github.com/clickbytes/ASAP/commit/ab11e9a0c4e97b0e9a177c4aac063afcf0e5b6fb) | Freeze matched-aperture oxygen forecast transfer | [P-0065](../protocols/P-0065.md) |
| 06:25:37 | [a7ca14c](https://github.com/clickbytes/ASAP/commit/a7ca14c8aa83c7498376ce42e466f19bd6df5153) | Freeze MaNGA aperture transfer and aggregate-only spectral census | — |
| 06:26:40 | [5725e1e](https://github.com/clickbytes/ASAP/commit/5725e1ed3c2c8124c0023b44f53ed5a94cb00155) | Freeze off-center radiation ray solver before grid computation | — |
| 06:27:28 | [14ba015](https://github.com/clickbytes/ASAP/commit/14ba0154fd2fb60d0330b4fa8def229a1b82da05) | Freeze validation of analytic Kepler windows on native observing metrics | [P-0066](../protocols/P-0066.md) |
| 06:28:04 | [5c123ea](https://github.com/clickbytes/ASAP/commit/5c123eaeb3dd7185409745f031a9d1c237986ae8) | Pin the 64-target Kepler metrics roster before download | — |
| 06:30:58 | [20d20c4](https://github.com/clickbytes/ASAP/commit/20d20c4b42e5fda2dc8b827d947e99fa2248eda5) | Publish direct cluster, radioactive mixture and forecast controls | [I-0057](../iterations/I-0057.md) · [I-0058](../iterations/I-0058.md) · [I-0062](../iterations/I-0062.md) · [I-0063](../iterations/I-0063.md) · [I-0064](../iterations/I-0064.md) · [I-0065](../iterations/I-0065.md) · [I-0066](../iterations/I-0066.md) · [I-0067](../iterations/I-0067.md) |
| 06:31:25 | [0e3a986](https://github.com/clickbytes/ASAP/commit/0e3a9869b227e998f8f7bd7285eeabbb70f7eb35) | Freeze early-epoch oxygen forecast extrapolation | [P-0067](../protocols/P-0067.md) |
| 06:34:07 | [e7e92f4](https://github.com/clickbytes/ASAP/commit/e7e92f421eaf7a6312a0a35c98188868de1c5199) | Freeze matched-aperture oxygen code and fresh simulation input digests | — |
| 06:34:41 | [36f2d97](https://github.com/clickbytes/ASAP/commit/36f2d97a0325ca953be5cdfe507716bf0e04692a) | Freeze early-epoch extrapolation implementation and archive pins | — |
| 06:36:23 | [0fcfa93](https://github.com/clickbytes/ASAP/commit/0fcfa93ff025593d54245336705262b4e07e2e41) | Preserve positive nonradial radius without changing the dust fixture | [P-0061](../protocols/P-0061.md) |
| 06:37:30 | [e7b967e](https://github.com/clickbytes/ASAP/commit/e7b967ed312ad53c7c9642243cef77446b7d4533) | Freeze SIMBA legacy tree versus corrected group provenance audit | [P-0068](../protocols/P-0068.md) |
| 06:40:07 | [fb26b5f](https://github.com/clickbytes/ASAP/commit/fb26b5f65605cf02082ec3ff10e4b21870fd1d9e) | Freeze same-star optical and infrared Solar fingerprint agreement test | [P-0069](../protocols/P-0069.md) |
| 06:41:41 | [a987794](https://github.com/clickbytes/ASAP/commit/a987794ea829a3a744a275f971613c6efff623f1) | Freeze descendant oxygen observation-error sensitivity | [P-0070](../protocols/P-0070.md) |
| 06:43:46 | [8a72705](https://github.com/clickbytes/ASAP/commit/8a72705e9c5d1df2a8f57dee6bc49af2c99e4de6) | Freeze native Kepler window and depth comparison implementation | — |
| 06:43:54 | [808c334](https://github.com/clickbytes/ASAP/commit/808c3343629f23928648ebe91b888e441ff9afaf) | Record matched aperture and early epoch oxygen forecast results | [I-0068](../iterations/I-0068.md) · [I-0069](../iterations/I-0069.md) |
| 06:44:43 | [0904555](https://github.com/clickbytes/ASAP/commit/09045555447e6baeb707268cb047593fc9da031d) | Freeze two-epoch oxygen uncertainty transport test | [P-0071](../protocols/P-0071.md) |
| 06:45:34 | [7fe8592](https://github.com/clickbytes/ASAP/commit/7fe85926f3b161e5183999d14f1e47b0413701ec) | Freeze oxygen residual scale transport implementation | — |
| 06:46:14 | [e6cfefd](https://github.com/clickbytes/ASAP/commit/e6cfefd1eed05e24100578003707e0b48007828a) | Preserve Kepler catalogue identifiers through roster eligibility | — |
| 06:46:36 | [939810a](https://github.com/clickbytes/ASAP/commit/939810ad5c1650e9b90d9ae7bff4757533319f8f) | Freeze exact native SIMBA catalogue identity and field audit | — |
| 06:47:08 | [868e840](https://github.com/clickbytes/ASAP/commit/868e840fdf901174098b8ff27c62b77fce08e57c) | Freeze third-simulator matched aperture oxygen forecast test | [P-0072](../protocols/P-0072.md) |
| 06:49:21 | [b948179](https://github.com/clickbytes/ASAP/commit/b948179a08f0bce1783c4b0c5e3f459c44f2b461) | Record native Kepler windows, oxygen uncertainty and SIMBA provenance | [I-0070](../iterations/I-0070.md) · [I-0071](../iterations/I-0071.md) · [I-0072](../iterations/I-0072.md) |
| 06:51:02 | [6978b37](https://github.com/clickbytes/ASAP/commit/6978b37d68d23d36a022051257e69f6ed720515f) | Freeze JADES paired mode and extraction oxygen proxy distortion test | [P-0073](../protocols/P-0073.md) |
| 06:51:42 | [2df6f6b](https://github.com/clickbytes/ASAP/commit/2df6f6b4bd6256b1520a8b989398301f05a1f7b9) | Pin documented JADES line schema amendment before scoring | [P-0073](../protocols/P-0073.md) |
| 06:52:55 | [260036b](https://github.com/clickbytes/ASAP/commit/260036b341d6d2653de150e37e4c862bcf0cfe34) | Freeze JADES paired line proxy implementation and source digest | — |
| 06:53:40 | [8ecea32](https://github.com/clickbytes/ASAP/commit/8ecea3280e6d46d0c384f94f69529aed679b065d) | Freeze denser off-center sky projection and independent interpolation checks | [P-0074](../protocols/P-0074.md) |
| 06:54:04 | [7e77fa9](https://github.com/clickbytes/ASAP/commit/7e77fa9bfc355922b9286842ab4bdc0536f82d3a) | Freeze optical and infrared Solar fingerprint implementation and input pins | — |
| 06:55:46 | [61e7528](https://github.com/clickbytes/ASAP/commit/61e75282c07c86af64b697794a6e2bf4e293b9d2) | Record JADES, Solar fingerprint and off-center dipole gates | [I-0073](../iterations/I-0073.md) · [I-0074](../iterations/I-0074.md) · [I-0075](../iterations/I-0075.md) |
| 06:56:06 | [d44a656](https://github.com/clickbytes/ASAP/commit/d44a656e73deab372d4fe076034058cad74fbde6) | Freeze late epoch bias transport for galaxy oxygen forecasts | [P-0075](../protocols/P-0075.md) |
| 06:56:54 | [ea38d2b](https://github.com/clickbytes/ASAP/commit/ea38d2bceb17cfa6fb004d8b46817015986ce8da) | Freeze joint residual transport code and Astrid CV archive digests | — |
| 06:57:43 | [b7cc62e](https://github.com/clickbytes/ASAP/commit/b7cc62e1e89500070c543ba0461e5b59a113689d) | Freeze conditional ACT hemisphere pair geometry power test | [P-0076](../protocols/P-0076.md) |
| 06:58:34 | [4231944](https://github.com/clickbytes/ASAP/commit/423194481f194ccba0134be5f77ee1967a4d0619) | Freeze fixed-worldline angular and redshift drift experiment | [P-0077](../protocols/P-0077.md) |

### Hour 07 UTC

| Time | Diff | Recorded change | Records touched |
|---|---|---|---|
| 07:01:46 | [6e99564](https://github.com/clickbytes/ASAP/commit/6e9956433161088c787aba7adfe4028b9190693a) | Freeze matched aperture measurement noise injection implementation | — |
| 07:02:48 | [b70cacf](https://github.com/clickbytes/ASAP/commit/b70cacf224613d507e2172d1ba5325a8807e9194) | Freeze late DES cobalt deposition information design | [P-0078](../protocols/P-0078.md) |
| 07:04:15 | [c2e1669](https://github.com/clickbytes/ASAP/commit/c2e1669d79f4fcefcf4a6ab02b24b6d29f205384) | Freeze flux blind late supernova radioactive cadence test | — |
| 07:04:35 | [2890944](https://github.com/clickbytes/ASAP/commit/28909444d94228ce49dccbaa4bc939d13aba5c07) | Freeze six volume SIMBA native gates and aperture forecast implementation | — |
| 07:05:24 | [e0063e6](https://github.com/clickbytes/ASAP/commit/e0063e6d8ffc139823d28faa83e1071ca6f8901f) | Freeze fixed endpoint null ray continuation for cosmological drift | — |
| 07:06:24 | [5495aa3](https://github.com/clickbytes/ASAP/commit/5495aa3b76bedb2c453dd232d60b3a262924677e) | Freeze empirical residual interval calibration under noisy galaxy inputs | [P-0079](../protocols/P-0079.md) |
| 07:07:40 | [523090e](https://github.com/clickbytes/ASAP/commit/523090ed5c6641e5b65cd1bf2fd27afa65c68b2a) | Record forecast calibration, aperture noise and radioactive timing design limits | [I-0076](../iterations/I-0076.md) · [I-0077](../iterations/I-0077.md) · [I-0078](../iterations/I-0078.md) |
| 07:08:08 | [b3862e8](https://github.com/clickbytes/ASAP/commit/b3862e8e3fc02fd396ff6b7fd6f2717551fc668d) | Specify draw-level Student t interval diagnostic before score | [P-0079](../protocols/P-0079.md) |
| 07:09:10 | [f4cbab2](https://github.com/clickbytes/ASAP/commit/f4cbab219c1c3a794fd49da432d95995dbb65c00) | Freeze empirical residual prediction intervals and proper scoring | — |
| 07:09:28 | [620a835](https://github.com/clickbytes/ASAP/commit/620a8353e61d5399cae3ea974cf051f36ff5cee6) | Freeze denser direct radiation dipole grid and withheld controls | — |
| 07:10:08 | [9f6b4e4](https://github.com/clickbytes/ASAP/commit/9f6b4e48af7a48ce20bb3b445d1fb31187b313b4) | Handle measurement stream tuple in empirical calibration replay | — |
| 07:12:20 | [67425c8](https://github.com/clickbytes/ASAP/commit/67425c89f89b8e77a79dfc4a27ca0848c3002d13) | Use frozen legacy SIMBA indices for merger tree ancestry | [P-0072](../protocols/P-0072.md) |
| 07:13:18 | [cb1e0ea](https://github.com/clickbytes/ASAP/commit/cb1e0eaa1b3c7e259c4643b55617c730b51dd027) | Freeze unlabeled depletion time alignment across hydrodynamic suites | [P-0080](../protocols/P-0080.md) |
| 07:14:37 | [fd324a1](https://github.com/clickbytes/ASAP/commit/fd324a11bd327c35a4ab9b88f176b5d785613b2c) | Select next published SIMBA box before outcomes after missing archive | [P-0080](../protocols/P-0080.md) |
| 07:15:22 | [18e1fe0](https://github.com/clickbytes/ASAP/commit/18e1fe02d206a6f7648fd1751c48984105b152ee) | Freeze independent CO conditioned local oxygen proxy survey transfer | [P-0081](../protocols/P-0081.md) |
| 07:17:18 | [005baa6](https://github.com/clickbytes/ASAP/commit/005baa603e372df4bbffe9a4258e7cc9afb2cad6) | Freeze xCOLD GASS to ALLSMOG oxygen transfer code and input digests | — |
| 07:18:26 | [0ff6d5d](https://github.com/clickbytes/ASAP/commit/0ff6d5db9d898f08c8fed5bcff5f7630b06db5c7) | Freeze matched Kepler chemical proxy candidate yield design | [P-0082](../protocols/P-0082.md) |
| 07:20:12 | [232990e](https://github.com/clickbytes/ASAP/commit/232990ed9f778c3f36d77dbd3ff41a09a4a9d68b) | Record corrected coverage, third simulator transfer and two observational design limits | [I-0079](../iterations/I-0079.md) · [I-0080](../iterations/I-0080.md) · [I-0081](../iterations/I-0081.md) · [I-0082](../iterations/I-0082.md) |
| 07:20:57 | [6f788c8](https://github.com/clickbytes/ASAP/commit/6f788c8549546c1df7e7936fdb187a636f2e50cf) | Freeze quasar metadata cosmic parallax sensitivity design | [P-0083](../protocols/P-0083.md) |
| 07:24:40 | [9e130f3](https://github.com/clickbytes/ASAP/commit/9e130f3a16d0743963e4ca1c4b25d6f06744b6c0) | Pin quasar metadata fallback and freeze Gaia three-instrument chemistry test | [P-0083](../protocols/P-0083.md) · [P-0084](../protocols/P-0084.md) |
| 07:28:10 | [b08cd09](https://github.com/clickbytes/ASAP/commit/b08cd09fd1dfdcf998882cc06a8154d4588f4b26) | Freeze Gaia chemistry roster and third-instrument scoring implementation | — |
| 07:28:25 | [3d8429d](https://github.com/clickbytes/ASAP/commit/3d8429d57d54aee81f304b598fedef328d1b7648) | Freeze cross simulator unlabeled depletion alignment implementation and pins | — |
| 07:28:46 | [9a87dcd](https://github.com/clickbytes/ASAP/commit/9a87dcdbe987cb0ce9a96e3330a4870be6ce4489) | Pin verified refined dipole grid and freeze ACT angular response code | — |
| 07:30:18 | [81e0ce6](https://github.com/clickbytes/ASAP/commit/81e0ce6a754f51893292c21cafba9cb6324e6e3a) | Resume pinned Gaia query batches and pace database capacity retries | — |
| 07:31:04 | [f09f4a4](https://github.com/clickbytes/ASAP/commit/f09f4a4e63b99cfdad74ea562397f4c8f979438c) | Freeze fixed worldline intermediate chemistry information comparison | [P-0085](../protocols/P-0085.md) |
| 07:31:32 | [ee3f7e3](https://github.com/clickbytes/ASAP/commit/ee3f7e3b3e960aff52210dab7d6d785ef61d7861) | Freeze matched Kepler roster and candidate outcome analysis code | — |
| 07:32:14 | [c46c2e5](https://github.com/clickbytes/ASAP/commit/c46c2e563ba17fd2d22ccdc4ab7781b7faa3771f) | Freeze reciprocal discrete displacement identifiability through ACT coverage | [P-0086](../protocols/P-0086.md) |
| 07:32:45 | [6d4440d](https://github.com/clickbytes/ASAP/commit/6d4440da03ff57f734d510541e3d9e4fd5d09dc9) | Pin official DR25 candidate delivery and independent count | — |
| 07:33:59 | [88bb737](https://github.com/clickbytes/ASAP/commit/88bb737490cdae25708a431bb0024abee17363d1) | Freeze proper motion metadata design with correlated covariance controls | — |
| 07:35:01 | [3d9a924](https://github.com/clickbytes/ASAP/commit/3d9a924ae61e3390f052f71dec27252505d0f940) | Freeze broadened uranium line and closed cohort contrast feasibility test | [P-0087](../protocols/P-0087.md) |
| 07:35:51 | [ace7b0c](https://github.com/clickbytes/ASAP/commit/ace7b0ce5c3a7664dd84233b29611da777f2b180) | Freeze broadened radioactive line matched filter implementation | [P-0087](../protocols/P-0087.md) |
| 07:36:15 | [e0cc6dc](https://github.com/clickbytes/ASAP/commit/e0cc6dc6af549b074e7592a03517a980124c701b) | Freeze second displaced observer grid and reciprocal template projection | — |
| 07:37:42 | [ceea510](https://github.com/clickbytes/ASAP/commit/ceea51013f1445e319be8395470b3b091c1c8368) | Freeze held out photoionization and unresolved flux mixture benchmark | [P-0088](../protocols/P-0088.md) |
| 07:38:49 | [bffb42b](https://github.com/clickbytes/ASAP/commit/bffb42b8a42ce5349910d48e5482f5b8b2d4d60a) | Freeze matched Kepler roster injection recovery audit | [P-0089](../protocols/P-0089.md) |
| 07:41:27 | [1dea4f4](https://github.com/clickbytes/ASAP/commit/1dea4f46a3d2600a25422958f803528b3763b5af) | Record astrometric, ACT, uranium, Kepler and simulator transport designs | [I-0083](../iterations/I-0083.md) · [I-0084](../iterations/I-0084.md) · [I-0085](../iterations/I-0085.md) · [I-0086](../iterations/I-0086.md) · [I-0087](../iterations/I-0087.md) · [I-0088](../iterations/I-0088.md) |
| 07:43:07 | [c7efc18](https://github.com/clickbytes/ASAP/commit/c7efc18fb4831bbb0d5524869b7ee60d1ac5847f) | Freeze redshift assignment versus accumulated proper time distinction | [P-0090](../protocols/P-0090.md) |
| 07:43:51 | [adeaef3](https://github.com/clickbytes/ASAP/commit/adeaef3c4e0a7f1b1c9db9d7510178d6a00f38b9) | Freeze weak source clock and redshift assignment budget implementation | — |
| 07:44:59 | [629e807](https://github.com/clickbytes/ASAP/commit/629e8073f0ce98b5c43586d3b2c112fd42f5f893) | Require CSV headers and correct NOIRLab batch output format | [P-0084](../protocols/P-0084.md) |
| 07:45:09 | [fab86ef](https://github.com/clickbytes/ASAP/commit/fab86ef3ed88af309daa4e77f0ea0a3e3b9716cb) | Freeze exact CAMELS chain pairing and midpoint information isolation | — |
| 07:48:29 | [8332528](https://github.com/clickbytes/ASAP/commit/8332528f67c66295c6a80d9f6c8accfa22ddbb15) | Score midpoint information and source proper-time budgets | [I-0089](../iterations/I-0089.md) · [I-0090](../iterations/I-0090.md) |
| 07:49:17 | [6e2bee7](https://github.com/clickbytes/ASAP/commit/6e2bee79f411c3576fa46019b1943502fa5b811f) | Freeze repeat-visit probabilistic chemical tag comparison | [P-0092](../protocols/P-0092.md) |
| 07:49:47 | [1cc350f](https://github.com/clickbytes/ASAP/commit/1cc350f2927b0ccdc12b7ce49f50e09662bf92df) | Pin matched Kepler injection implementation and inputs | — |
| 07:51:20 | [f316ca4](https://github.com/clickbytes/ASAP/commit/f316ca4414ae00fe7267f18e0a6478a69364f51b) | Freeze local oxygen calibration evaluation across PHANGS hosts | [P-0093](../protocols/P-0093.md) |
| 07:51:47 | [ac6f235](https://github.com/clickbytes/ASAP/commit/ac6f235face768e01112ba7233eaac20a958acd1) | Freeze nebular oxygen line observation operator | — |
| 07:52:46 | [febd6ea](https://github.com/clickbytes/ASAP/commit/febd6eabc57fa311e39b6b86ba4e73e2be2ece18) | Record fixed Kepler injection support and pin PHANGS reference | [I-0091](../iterations/I-0091.md) · [P-0093](../protocols/P-0093.md) |
| 07:53:58 | [8b057e2](https://github.com/clickbytes/ASAP/commit/8b057e252d86e84ef14f626ca60392a3e0c7b938) | Freeze isotope-information and survival comparison | [P-0094](../protocols/P-0094.md) |
| 07:54:31 | [3514eef](https://github.com/clickbytes/ASAP/commit/3514eef8ec5a45ec7afafadb37453b48a778885a) | Freeze reused-cohort oxygen measurement sensitivity | [P-0091](../protocols/P-0091.md) |
| 07:54:54 | [44aa52f](https://github.com/clickbytes/ASAP/commit/44aa52f682d3252f2e78e5c92501e0cfcea70c07) | Pin validated conditional off-center grids before reciprocal comparison | — |
| 07:55:12 | [6060401](https://github.com/clickbytes/ASAP/commit/60604011212e39565f05dc1cfae8db8cd2f7b244) | Accept native FITS supersets while reading only frozen fields | — |
| 07:56:35 | [a6e656a](https://github.com/clickbytes/ASAP/commit/a6e656a3725999754bc98ac586ec80da5d9b8aa9) | Pin production scenario extraction and closed isotope interval solver | — |
| 07:57:50 | [cc704cb](https://github.com/clickbytes/ASAP/commit/cc704cb47fb94582ed5342cf939ab72541fd854a) | Record shape degeneracy, oxygen observation and isotope feasibility | [I-0092](../iterations/I-0092.md) · [I-0093](../iterations/I-0093.md) · [I-0094](../iterations/I-0094.md) |
| 07:58:38 | [1048b3f](https://github.com/clickbytes/ASAP/commit/1048b3f32d0dc308e102f1dadf0545217b0b2e99) | Freeze low-redshift Thomson-mixing design | [P-0095](../protocols/P-0095.md) |
| 07:59:41 | [929a3d5](https://github.com/clickbytes/ASAP/commit/929a3d513320b7e31b02d38794e78a12d28844aa) | Pin central ray inputs and synthetic Thomson mixing solver | — |

### Hour 08 UTC

| Time | Diff | Recorded change | Records touched |
|---|---|---|---|
| 08:00:19 | [7229f94](https://github.com/clickbytes/ASAP/commit/7229f947a6988a45c9fdb92320e2ea8347cc50db) | Freeze central-cone spectral distortion extension across reionization | [P-0096](../protocols/P-0096.md) |
| 08:02:14 | [21f0240](https://github.com/clickbytes/ASAP/commit/21f0240b4055c306ed1820c704d1809783958f6d) | Record low-redshift distortion and freeze the extended cone implementation | [I-0095](../iterations/I-0095.md) |
| 08:02:24 | [ec39dfc](https://github.com/clickbytes/ASAP/commit/ec39dfcddd53f22751b752a28fbb0421b8810854) | Freeze reused midpoint noise sensitivity and independent host folds | — |
| 08:04:19 | [b204c75](https://github.com/clickbytes/ASAP/commit/b204c75b02c69f8a05ba3a10f63c94c6728e3eec) | Freeze JADES line-by-line oxygen observation support audit | [P-0097](../protocols/P-0097.md) |
| 08:04:56 | [9660dea](https://github.com/clickbytes/ASAP/commit/9660dea983a1f70c2ee0f9c9e96f4f6ff25bf9f4) | Freeze repeat-visit abundance probability scoring | — |
| 08:07:00 | [830beab](https://github.com/clickbytes/ASAP/commit/830beabf4364f8d6effffce78c654446ce046199) | Freeze the midpoint forecast and photoionization bridge | [P-0098](../protocols/P-0098.md) |
| 08:07:34 | [ea1596b](https://github.com/clickbytes/ASAP/commit/ea1596b6c68e98f9ccb9c1ad79ad82114f3d0ce3) | Accept the documented VizieR catalog units row | — |
| 08:10:07 | [61700dc](https://github.com/clickbytes/ASAP/commit/61700dcb2d2685d2109909aeece723cb511ad5ec) | Score midpoint noise, repeat labels and held-out nebular hosts | [I-0095](../iterations/I-0095.md) · [I-0096](../iterations/I-0096.md) · [I-0097](../iterations/I-0097.md) · [I-0098](../iterations/I-0098.md) |
| 08:11:22 | [e6e9698](https://github.com/clickbytes/ASAP/commit/e6e96987756f3f6cb23f1422692be9f5f73bbf81) | Freeze local distance-shell chemical-tag replication design | [P-0099](../protocols/P-0099.md) |
| 08:13:44 | [55bcab0](https://github.com/clickbytes/ASAP/commit/55bcab0ec7ba9dde2d233762a1e4a3a4116d6af1) | Freeze stochastic-divergence protocol and JADES line-support implementation | [P-0100](../protocols/P-0100.md) |
| 08:14:44 | [212ebe6](https://github.com/clickbytes/ASAP/commit/212ebe6caed209709db3359f73aa5a7915dee4d4) | Project the frozen JADES columns into the score interface | — |
| 08:15:30 | [db5268e](https://github.com/clickbytes/ASAP/commit/db5268e4f61dcaa1a1df6fa5a375b813530c3b49) | Freeze JADES-shaped incomplete-spectrum recovery sensitivity | [P-0101](../protocols/P-0101.md) |
| 08:16:56 | [11b65ad](https://github.com/clickbytes/ASAP/commit/11b65adead4394be07ef0c92f74bf063885fb873) | Pin observed error sources and signed-flux synthetic likelihood | — |
| 08:19:36 | [20ef0d3](https://github.com/clickbytes/ASAP/commit/20ef0d3133dd7c0d94e3fc19db4c5f60704cf3ce) | Publish distortion and distant spectral feasibility checkpoints | [I-0092](../iterations/I-0092.md) · [I-0099](../iterations/I-0099.md) · [I-0100](../iterations/I-0100.md) · [I-0101](../iterations/I-0101.md) · [P-0102](../protocols/P-0102.md) |
| 08:20:53 | [6e18f1e](https://github.com/clickbytes/ASAP/commit/6e18f1e18cb14fb4ceeedbc13c96c14ae28fad6b) | Freeze paired oxygen interval and descendant observation tests | — |
| 08:22:06 | [98b6ec6](https://github.com/clickbytes/ASAP/commit/98b6ec6966e45f9e02f3cbc3ab5328cfe3c39a4a) | Freeze FRB dispersion shape and electron-history degeneracy test | [P-0103](../protocols/P-0103.md) |
| 08:23:30 | [8d8b518](https://github.com/clickbytes/ASAP/commit/8d8b518fbc7da0f34c0ff9bd1730961aa0cc8015) | Pin FRB metadata and curved electron-column integrator | — |
| 08:24:28 | [8b879a1](https://github.com/clickbytes/ASAP/commit/8b879a1c856e79e6349fadb9c456f13640f61d50) | Freeze empirical-region coadd and oxygen retrieval comparison | [P-0104](../protocols/P-0104.md) |
| 08:26:05 | [b8011cc](https://github.com/clickbytes/ASAP/commit/b8011cc71600fcccaa0af41891a0c8f0ebfe82b2) | Pin exact mirrored stellar distance-shell comparison | — |
| 08:27:18 | [20510dd](https://github.com/clickbytes/ASAP/commit/20510dd793cb4003a0ac1309914ca88de865ab40) | Freeze selective midpoint update from observable spectral agreement | [P-0105](../protocols/P-0105.md) |
| 08:28:06 | [8becf85](https://github.com/clickbytes/ASAP/commit/8becf858fa0a9d90bdbe1d8d742f151c27def634) | Score end-to-end oxygen recovery and its observation limits | [I-0100](../iterations/I-0100.md) · [I-0102](../iterations/I-0102.md) · [I-0103](../iterations/I-0103.md) · [I-0104](../iterations/I-0104.md) · [I-0105](../iterations/I-0105.md) |
| 08:28:51 | [eaec491](https://github.com/clickbytes/ASAP/commit/eaec49129ea68e1effc0ca6cb698214d05ae0af9) | Freeze heterogeneous charge-exposure clock design | [P-0106](../protocols/P-0106.md) |
| 08:29:42 | [1bf9bed](https://github.com/clickbytes/ASAP/commit/1bf9bedebe63afa8cd3948d49a0899e30a90b30f) | Pin analytical and numerical charge-history survival controls | — |
| 08:30:53 | [763d49b](https://github.com/clickbytes/ASAP/commit/763d49b621ede82e57f4d2735f3fa5fe9e11ed48) | Freeze paired supernova rise and decline redshift contrast | [P-0107](../protocols/P-0107.md) |
| 08:31:50 | [ec388f4](https://github.com/clickbytes/ASAP/commit/ec388f4a35cf32b182c27a8c84fef826528a07b6) | Pin joint DES rise and decline fits on the frozen event sample | — |
| 08:32:50 | [bd1a122](https://github.com/clickbytes/ASAP/commit/bd1a12227aaa2190f709cd4e4de5aeadd2320ce5) | Freeze alternate band controls for supernova shape trend | [P-0108](../protocols/P-0108.md) |
| 08:33:48 | [74d62cf](https://github.com/clickbytes/ASAP/commit/74d62cfc9962e7fae384529441aad98b4f0920dc) | Pin nearest-rest-band and observer-band fixed-effect tests | — |
| 08:34:08 | [5c18132](https://github.com/clickbytes/ASAP/commit/5c18132996d10940f7a539abd6730fbdbd8c47af) | Pin native stochastic-realization pairing and survival diagnostics | — |
| 08:35:27 | [1fa3eaf](https://github.com/clickbytes/ASAP/commit/1fa3eaf0272622dd51dd757a29a7d30df898b927) | Freeze native dark matter membership overlap counterfactual test | [P-0109](../protocols/P-0109.md) |
| 08:36:27 | [e7459d0](https://github.com/clickbytes/ASAP/commit/e7459d09fac93c872f32f4771b6b8dbb32094f6c) | Pin bounded native snapshot particle-ID retrieval | — |
| 08:37:51 | [5611fdd](https://github.com/clickbytes/ASAP/commit/5611fdd91b90d05b4b02659ef98b5da9d20d5141) | Publish clock controls and pin bounded membership data | [I-0101](../iterations/I-0101.md) · [I-0104](../iterations/I-0104.md) · [I-0106](../iterations/I-0106.md) · [I-0107](../iterations/I-0107.md) · [I-0108](../iterations/I-0108.md) · [I-0109](../iterations/I-0109.md) |
| 08:38:06 | [7d64584](https://github.com/clickbytes/ASAP/commit/7d6458489838eb5b370aff8c99fb671c0b3a77b5) | Pin held-host measured-spectrum coadd implementation | — |
| 08:38:57 | [2be34a8](https://github.com/clickbytes/ASAP/commit/2be34a8248c061e8c96db5aa5d41812174a6ab65) | Freeze factorial oxygen and excitation mixing contrasts | [P-0110](../protocols/P-0110.md) |
| 08:40:01 | [7df11de](https://github.com/clickbytes/ASAP/commit/7df11de0d252b2bc7b0cbb878a5aea0b472f11fa) | Freeze empirical joint chemical repeat-error calibration | [P-0111](../protocols/P-0111.md) |
| 08:40:52 | [836c531](https://github.com/clickbytes/ASAP/commit/836c531f775078f3054f10d8c3a18ba8203ec031) | Pin held-sky empirical abundance-error calibration | — |
| 08:42:23 | [1e5efcd](https://github.com/clickbytes/ASAP/commit/1e5efcd6acbd08837e2a3403b060ea37d09b09e7) | Freeze idealized spectral precision allocation design | [P-0112](../protocols/P-0112.md) |
| 08:43:09 | [a04373a](https://github.com/clickbytes/ASAP/commit/a04373a63b8aca1b33c73c1162244552eebe2d95) | Pin paired error-budget and baseline-reproduction implementation | — |
| 08:43:25 | [5f6be69](https://github.com/clickbytes/ASAP/commit/5f6be69e6d5b2a8989bf3cba78d3a033bcafbce8) | Pin all completed third-survey Gaia query responses | — |
| 08:44:03 | [b4ccba1](https://github.com/clickbytes/ASAP/commit/b4ccba1b0b0bae5f805627eaebf2d5f470a48bbf) | Pin selective oxygen updates with draw-level lineage calibration | — |
| 08:44:27 | [b0f0703](https://github.com/clickbytes/ASAP/commit/b0f070339718fe6e0e36bd90520e51624f76267b) | Freeze overlap-calibrated sky and distance chemistry comparison | [P-0113](../protocols/P-0113.md) |
| 08:45:02 | [ab6cf54](https://github.com/clickbytes/ASAP/commit/ab6cf54d9b7ecbac54204d26b74604e1a4924d6f) | Freeze reduced iron-calcium tri-instrument repeatability test | [P-0114](../protocols/P-0114.md) |
| 08:46:06 | [253cac7](https://github.com/clickbytes/ASAP/commit/253cac781b74d2b56a660bb76799f2b0663207e9) | Pin two-coordinate Gaia mask and held-out comparisons | — |
| 08:46:36 | [900a3d7](https://github.com/clickbytes/ASAP/commit/900a3d7ba4e375cd702cc90f9e1d7034c16963bc) | Pin paired oxygen and excitation source mixtures | — |
| 08:48:43 | [49c22a9](https://github.com/clickbytes/ASAP/commit/49c22a9990d92f5dee0fb459f1215b05186a9fb9) | Freeze proper-score blending of direct and uncertain spectral forecasts | [P-0115](../protocols/P-0115.md) |
| 08:49:58 | [bd7d497](https://github.com/clickbytes/ASAP/commit/bd7d497fa708cd868ddd4ff30b2b89b594ded84a) | Pin calibrated mixtures of normalized predictive densities | — |
| 08:51:15 | [06a4543](https://github.com/clickbytes/ASAP/commit/06a4543b4bd98a501fc518d791d1bfa7fea90acd) | Freeze heterogeneous supernova time-shape selection controls | [P-0116](../protocols/P-0116.md) |
| 08:52:05 | [3b358f5](https://github.com/clickbytes/ASAP/commit/3b358f5c99fba10a4b1f4176bd2939fb33113f13) | Pin paired DES shape injections and true-on-retained controls | — |
| 08:52:21 | [ea5242b](https://github.com/clickbytes/ASAP/commit/ea5242b7c1f1d03cee0d3725d53391ba9085e3d0) | Publish survey comparability and spectral observation decision records | [I-0110](../iterations/I-0110.md) · [I-0111](../iterations/I-0111.md) · [I-0112](../iterations/I-0112.md) · [I-0113](../iterations/I-0113.md) · [I-0114](../iterations/I-0114.md) · [I-0115](../iterations/I-0115.md) · [I-0116](../iterations/I-0116.md) |
| 08:53:31 | [f78f807](https://github.com/clickbytes/ASAP/commit/f78f807ff84a3277725fe747823207b22ddc8c96) | Freeze fixed forecast blend transport to separate TNG phases | [P-0117](../protocols/P-0117.md) |
| 08:54:24 | [e027ac8](https://github.com/clickbytes/ASAP/commit/e027ac85147aa810acddc4b63c478ebf64dc3046) | Pin disjoint TNG forecast mixture transport | — |
| 08:56:09 | [6c4049c](https://github.com/clickbytes/ASAP/commit/6c4049cb53ed7001add7b9067fa772fa45a19435) | Freeze observed masked-line prediction on held-out JADES fields | [P-0118](../protocols/P-0118.md) |
| 08:57:07 | [1fe61f4](https://github.com/clickbytes/ASAP/commit/1fe61f4786726b0ad2a7ae4174ca17aec19d6392) | Pin observed line closure and exact dark matter core joins | — |
| 08:58:12 | [a2c88eb](https://github.com/clickbytes/ASAP/commit/a2c88eb87a1eb1074e04d396e31093556f7893a8) | Freeze red sulfur closure control on masked JADES spectra | [P-0119](../protocols/P-0119.md) |
| 08:59:05 | [25e2c12](https://github.com/clickbytes/ASAP/commit/25e2c12ca7cf8526f42ecf847e6b963d720b1ed1) | Pin observed doublet closure test with sulfur lines excluded | — |
| 08:59:37 | [390fb97](https://github.com/clickbytes/ASAP/commit/390fb9721a7ae3298d6f28ec45d47e982f95fb4a) | Accept trailing ungrouped dark matter outside native FOF membership | — |
| 08:59:53 | [8359718](https://github.com/clickbytes/ASAP/commit/8359718a92851ccbbf962029950c5d367fd241dc) | Freeze held-field calibration of observed masked-line predictions | [P-0120](../protocols/P-0120.md) |

### Hour 09 UTC

| Time | Diff | Recorded change | Records touched |
|---|---|---|---|
| 09:00:07 | [bb2f346](https://github.com/clickbytes/ASAP/commit/bb2f3469e0e1d1337dce324c44177e85ef492a0c) | Pin held-octant calibration and four-way region support matching | — |
| 09:03:00 | [8f7accb](https://github.com/clickbytes/ASAP/commit/8f7accbe3508d46a25cd626e57050409c591a908) | Freeze cross-field emission line calibration | — |
| 09:04:43 | [9e70ecc](https://github.com/clickbytes/ASAP/commit/9e70eccb12b9cc7b3050ae911e4c712284d0461e) | Register bright-line baseline for JADES closure | [P-0121](../protocols/P-0121.md) |
| 09:05:38 | [711a82a](https://github.com/clickbytes/ASAP/commit/711a82a5617326faa75242b101cf355a040371e4) | Freeze held bright-line comparator and data pins | — |
| 09:06:15 | [a060020](https://github.com/clickbytes/ASAP/commit/a060020e101e77c0f14d0e370d383b6796ae4d9c) | Register equal-information JADES neighbor comparison | [P-0122](../protocols/P-0122.md) |
| 09:07:07 | [90b7e9b](https://github.com/clickbytes/ASAP/commit/90b7e9b68d976aa5cbddc8d8fc19ad745cf12feb) | Freeze full visible-ratio neighbor comparator | — |
| 09:09:11 | [782fe65](https://github.com/clickbytes/ASAP/commit/782fe65115c15c37edbba73f4da499e11172bf22) | Publish transport, masked line closure, and survey gates | [I-0117](../iterations/I-0117.md) · [I-0118](../iterations/I-0118.md) · [I-0119](../iterations/I-0119.md) · [I-0120](../iterations/I-0120.md) · [I-0121](../iterations/I-0121.md) · [I-0122](../iterations/I-0122.md) · [I-0123](../iterations/I-0123.md) · [I-0124](../iterations/I-0124.md) · [I-0125](../iterations/I-0125.md) · [I-0126](../iterations/I-0126.md) |
| 09:09:41 | [4ceef26](https://github.com/clickbytes/ASAP/commit/4ceef2621d1cc487b8ff6da3c7f2d1dbddf048d9) | Register Butterfly match-support attrition audit | [P-0123](../protocols/P-0123.md) |
| 09:10:19 | [66351c5](https://github.com/clickbytes/ASAP/commit/66351c50ea92a7f0593e1d953f0174e95806a2de) | Freeze Butterfly stage-by-stage support audit | — |
| 09:13:59 | [edd116e](https://github.com/clickbytes/ASAP/commit/edd116e490bf5d04163ebb1028d4c84d40e992ff) | Document match attrition and independent field acquisition | [I-0126](../iterations/I-0126.md) · [I-0127](../iterations/I-0127.md) |
| 09:17:31 | [85a0925](https://github.com/clickbytes/ASAP/commit/85a092579bc57f1e90a9d236870484659e3f58d3) | Close six-hour research session and verify replay inputs | — |
