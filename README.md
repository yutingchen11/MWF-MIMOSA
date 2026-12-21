# MWF-MIMOSA

MWF-MIMOSA is a Pulseq-based MRI acquisition and reconstruction framework for myelin water fraction mapping.

Please run `setup.m` first to initialize the required MATLAB paths.

## Dependencies

- MATLAB with the Parallel Computing Toolbox (dictionary generation), the Image Processing Toolbox (mapping), and the Deep Learning Toolbox with a supported GPU (GACELLE MWF fitting). The reconstruction has been run with MATLAB R2024b.
- [Pulseq](https://pulseq.github.io/) on the MATLAB path; the reconstruction reads the `.seq` file. Pulseq 1.5.2 reads the provided `.seq` files.
- [SEPIA](https://github.com/kschan0214/sepia) for the MWF stage (`BipolarEddyCorrect`).
- [chi-separation](https://github.com/SNU-LIST/chi-separation) for the chi-separation stage. Set `home_directory` to its folder before running `mapping_mwf_mimosa_general.m` (see `setup.m`). According to `chi_sep.m`, the tool relies on MEDI, STI Suite, SEGUE and mritools (ROMEO).
- Siemens raw data are read with `mapVBVD2` (included in `02_Recon/utils`).

## Pulseq Sequence

- Download the Pulseq sequence programming environment from [Pulseq](https://pulseq.github.io/) and add it to the MATLAB path.
- Run `01_Pulse_Seq/write_MWF_MIMOSA_1mm.m` to generate the Pulseq sequence file for the 1 mm isotropic protocol.
- Run `01_Pulse_Seq/write_MWF_MIMOSA_700um.m` to generate the Pulseq sequence file for the 700 µm isotropic protocol.
#### Sequnece Updates
- Added an alternative sequence version with extended T2-preparation RF pulses (*_T2prep4p3ms) to reduce the peak RF amplitude and accommodate MRI scanners with limited RF transmit voltage.

## Reconstruction

The baseline zero-shot reconstruction code is forked from:

- [ZS-SSL](https://github.com/byaman14/ZS-SSL)
- [Zero-DeepSub](https://github.com/yohan-jun/Zero-DeepSub)

### Installation

The required dependencies are provided in:

```bash
02_Recon/zsssl_recon_1mm/environment_tf2.yml
```

They can be installed using:

```bash
conda env create -f 02_Recon/zsssl_recon_1mm/environment_tf2.yml
```

### Data

The raw MWF-MIMOSA data with 1 mm isotropic resolution can be downloaded from [Zenodo](https://zenodo.org/uploads/19869702).

After downloading the raw data, place it in:

```bash
02_Recon/rawdata
```

### Reconstruction Pipeline

#### 1. Preprocessing

Run the following MATLAB script to prepare the raw data for zero-shot self-supervised reconstruction:

```matlab
02_Recon/prepare_data_for_zsssl_recon_1mm.m
```

or

```matlab
02_Recon/prepare_data_for_zsssl_recon_700um.m
```

#### 2. Training

Run one of the following scripts to perform multi-contrast and multi-slice zero-shot self-supervised learning training:

```bash
python 02_Recon/zsssl_recon_1mm/zs_ssl_train_multi_mask_batch_v10_ms.py
```

or

```bash
python 02_Recon/zsssl_recon_700um/zs_ssl_train_multi_mask_batch_v10_ms.py
```

Before training, reconstruction hyperparameters can be adjusted in `parser_ops.py` under the corresponding reconstruction folder.

#### 3. Inference

Run one of the following notebooks to load the checkpoints saved during training and perform inference:

```bash
02_Recon/zsssl_recon_1mm/zs_ssl_inference_ms.ipynb
```

or

```bash
02_Recon/zsssl_recon_700um/zs_ssl_inference_ms.ipynb
```

## Parameter Estimation

The parameter estimation pipeline is adapted from:

- [GACELLE](https://github.com/kschan0214/gacelle)
- [MIMOSA](https://github.com/yutingchen11/MIMOSA)
- [chi-separation](https://github.com/SNU-LIST/chi-separation)

Run the scripts below from `03_ParamEstimation`; they load `dict/` and `utils/` with relative paths.

### 1. Dictionary Generation

Run one of the following MATLAB scripts to generate the dictionary:

```matlab
03_ParamEstimation/gen_MWF_MIMOSA_dict_1mm.m
```

or

```matlab
03_ParamEstimation/gen_MWF_MIMOSA_dict_700um.m
```

The 1 mm dictionary (67,632 T1/T2 entries x 14 contrasts x 126 T2* x 50 B1 values) is about 48 GB in double precision. At about 12 s per simulation call, generating it takes roughly 5 h with `parpool(4)`. `mapping_mwf_mimosa_general.m` loads it in full, so plan memory accordingly.

### 2. Mapping

Run one of the following MATLAB scripts to perform parameter estimation for both resolutions:

```matlab
03_ParamEstimation/mapping_mwf_mimosa_general.m
```


## Copyright and License Notice

This project is licensed for non-commercial research use only.

For other purposes, please contact:

```text
ychen156@mgh.harvard.edu
```
