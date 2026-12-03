% 1. generate the selected dictionary (1mm or 700um) before mapping
% 2. install sepia Tool: https://github.com/kschan0214/sepia
% 3. install χ-separation Tool and setuo the x-separation tool directory path: https://github.com/SNU-LIST/chi-separation
%%
addpath(genpath('gacelle-mwf-mimosa'));  
addpath(genpath('utils'));  
%% load look up table
load('dict/ielookup_4mimosa.mat');
%%
ptr = '700um';% '1mm', '700um'

%% load dictd
if strcmp(ptr, '1mm')
    dict = h5read('dict/dict_mwf_mimosa_bp_50b1_126T2s_1mm.h5','/dict');
elseif strcmp(ptr,'700um')
    dict = h5read('dict/dict_mwf_mimosa_bp_50b1_126T2s_700um.h5','/dict');
end
t2s_entries  = [1:1:100, 105:5:200 210:50:500];
%% load recon data
if strcmp(ptr, '1mm')
    load('../02_Recon/zsssl_recon_1mm/recon/mwf_mimosa_R8_zsssl_tfv2.mat');
    path_B1 = '../02_Recon/rawdata/dcm_b1_tfl_b1map_20260302130524_6001.nii';
elseif strcmp(ptr,'700um')
    load('../02_Recon/zsssl_recon_700um/recon/mwf_mimosa_R8_zsssl_tfv2.mat');
    path_B1 = '../02_Recon/rawdata/dcm_b1_tfl_b1map_20260302130524_6001.nii';
end
%--------------------------------------------------------------------------
%% if save nifti files
is_save_nii = 1;
%--------------------------------------------------------------------------
%% set protocol for 1mm iso
%--------------------------------------------------------------------------
if strcmp(ptr, '1mm')

    param.esp             = 5.8 * 1e-3;
    param.turbo_factor    = 127;
    
    param.TR          = 4500e-3 - 5.8*127e-3 + 27.7*127e-3 - 162.4*2e-3;
    param.alpha_deg   = 4;
    param.num_reps    = 5;
    param.echo2use    = 1;
    param.gap_between_readouts    = 900e-3;
    param.time2relax_at_the_end   = 0;
    
    
    
    % ##### mgre
    param.TE_mte = [1.98:2.58:26.5].*1e-3;
    param.TR_mte = 27.7e-3;
    param.esp_mte = 2.58e-3;
    nechoes = length(param.TE_mte);
    param.ncontrast =4+nechoes;%nacq
    
    TR                      = param.TR;
    num_reps                = 5;
    echo2use                = 1;
    gap_between_readouts    = 900e-3;
    time2relax_at_the_end   = 0;
    alpha_deg = 4;
    esp             = param.esp;
    turbo_factor    = param.turbo_factor;
    
    TR_mte = param.TR_mte;
    esp_mte = param.esp_mte;
    TEs = param.TE_mte;
    nechoes = length(TEs);
    
    assert(isequal(size(img_zsssl), [201 224 192 14]), '1mm reconstruction should be 201x224x192x14.');
    img_all = zeros([240,224,192,14], 'like', img_zsssl);
    slc_str = 30;
    slc_end = 230;
    img_all(slc_str:slc_end,:,:,:) = img_zsssl;% use when skip neck; use 1:end if need neck

elseif strcmp(ptr,'700um')
    param.esp             = 5.8 * 1e-3;
    param.turbo_factor    = 119;
    % t_T2prep_short =  109.7e-3 + 5.8e-3*127;
    param.TR          = 4500e-3 - 5.8*119e-3 + 29.4*119e-3 - (900e-3 -param.esp*param.turbo_factor-1e-3)*2;
    param.alpha_deg   = 4;
    param.num_reps    = 5;
    param.echo2use    = 1;
    param.gap_between_readouts    = 900e-3;
    param.time2relax_at_the_end   = 0;
    
    
    % ##### mgre
    param.TE_mte = [2.38:3:26.5].*1e-3;
    param.TR_mte = 29.4e-3;
    param.esp_mte = 3e-3;
    nechoes = length(param.TE_mte);
    param.ncontrast = 4+nechoes;
    
    TR                      = param.TR;
    num_reps                = 5;
    echo2use                = 1;
    gap_between_readouts    = 900e-3;
    time2relax_at_the_end   = 0;
    alpha_deg = 4;
    esp             = param.esp;
    turbo_factor    = param.turbo_factor;
    
    TR_mte = param.TR_mte;
    esp_mte = param.esp_mte;
    TEs = param.TE_mte;
    nechoes = length(TEs);
    
    assert(isequal(size(img_zsssl), [221 320 274 13]), '700um reconstruction should be 221x320x274x13.');
    img_all = zeros([286,320,274,13], 'like', img_zsssl);
    slc_str = 61;
    slc_end = 281;
    img_all(slc_str:slc_end,:,:,:) = img_zsssl;% use when skip neck; use 1:end if need neck
end

img = abs(img_all);

%--------------------------------------------------------------------------
%% Load b1 map and resize
%--------------------------------------------------------------------------

matrix_size = [size(img,1),size(img,2),size(img,3)];

img_b1_load = niftiread(path_B1);
img_b1 = double(img_b1_load)/800;       % reference fa 800
% img_b1 = flip(img_b1, 1);  
img_b1 = permute(img_b1, [2 1 3]); 
img_b1 = flip(img_b1,2); %  

if strcmp(ptr, '1mm')
    voxel_size = [1 1 1];
    img_b1 = imresize3(img_b1, [240,240,195]); % 1mm reference geometry
    img_b1 = img_b1(:,9:end-8,2:end-2);
elseif strcmp(ptr, '700um')
    voxel_size = [0.7 0.7 0.7];
    img_b1 = imresize3(img_b1, [286,320,274]); % 700um reference geometry
end
assert(isequal(size(img_b1), matrix_size), 'B1 map size must match image size.');

imagesc3d2(img_b1, s(img_b1)/2, 51, [-0,-0,0], [0,2])
imagesc3d2(img(:,:,:,1), s(img(:,:,:,1))/2, 52, [-0,-0,0], [0,2e-4])

save('B1_4mimosa.mat','img_b1')
%--------------------------------------------------------------------------
%% single compartment dict fitting for T1/T2/T2*/PD/IE mapping
%--------------------------------------------------------------------------


single_comp_dict_fitting;


imagesc3d2(sq(T1_map), s(sq(T1_map(:,:,:)))/2+[30 0 0], 1, [180 180 180], [0 3000]);colormap hot
imagesc3d2(sq(T2_map), s(sq(T1_map(:,:,:)))/2+[30 0 0], 2, [180 180 180], [0 200]);colormap hot
imagesc3d2(sq(T2s_map), s(sq(T1_map(:,:,:)))/2+[30 0 0], 3, [180 180 180], [0 200]);colormap hot
imagesc3d2(sq(PD_map), s(sq(T1_map(:,:,:)))/2+[30 0 10], 4, [180 180 180], [0 max(abs(PD_map(:)))]);colormap gray
imagesc3d2(sq(IE_map), s(sq(T1_map(:,:,:)))/2+[30 0 10], 5, [180 180 180], [0 1]);colormap gray


save('mapping_mwf_mimosa_R8_bp_zsssl.mat','T1_map','T2_map','T2s_map','PD_map','IE_map','img_all','-v7.3')
% save nii files
if is_save_nii
    nii_T1 = make_nii(sq((T1_map)), voxel_size);
    save_nii(nii_T1,'mimosa_R8_T1.nii');
    nii_T2 = make_nii(sq((T2_map)), voxel_size);
    save_nii(nii_T2,'mimosa_R8_T2.nii');
    nii_T2s = make_nii(sq((T2s_map)), voxel_size);
    save_nii(nii_T2s,'mimosa_R8_T2s.nii');
    nii_pd = make_nii(sq((PD_map)), voxel_size);
    save_nii(nii_pd,'mimosa_R8_pd.nii');
end

%--------------------------------------------------------------------------
%% GACELLE based MWF mapping
%--------------------------------------------------------------------------
MWF_init_optm;% initialization

single_slc_check = 1;% single slc quick check 

MWF_est_GACELLE;

save('gacelle_sub5_A05.mat','results_3D','-v7.3')

if is_save_nii
    MWF = single(sq( results_3D.MWF));
    nii = make_nii(MWF, voxel_size);   
    nii.hdr.dime.datatype = 16;          
    nii.hdr.dime.bitpix = 32;
    save_nii(nii,'mimosa_R8_MWF.nii')
    
    IEW = single(sq(results_3D.IEW));
    nii = make_nii(IEW, voxel_size);   
    nii.hdr.dime.datatype = 16;          
    nii.hdr.dime.bitpix = 32;
    save_nii(nii,'mimosa_R8_IEW.nii')
    
    FW = single(results_3D.FW);
    nii = make_nii(FW, voxel_size);   
    nii.hdr.dime.datatype = 16;         
    nii.hdr.dime.bitpix = 32;
    save_nii(nii,'mimosa_R8_FW.nii')
end

% Define maps even when NIfTI saving is disabled.
MWF = single(sq(results_3D.MWF));
IEW = single(sq(results_3D.IEW));
FW = single(results_3D.FW);

imagesc3d2( MWF, s(MWF)/2+[20 0 0], 12, [180,180,180], [0 0.3])
imagesc3d2( IEW, s(IEW)/2+[20 0 0], 13, [180,180,180], [0 1])
imagesc3d2( FW, s(FW)/2+[20 0 0], 14, [180,180,180], [0 1])


%--------------------------------------------------------------------------
%% chi separation
%--------------------------------------------------------------------------

chi_sep;

imagesc3d2( x_para, s(x_para)/2+[20 0 0], 22, [180,180,180], [0 0.1])
imagesc3d2( x_dia, s(x_dia)/2+[20 0 0], 23, [180,180,180], [0 0.1])
imagesc3d2( x_tot, s(x_tot)/2+[20 0 0], 24, [180,180,180], [-0.1 0.1])

save(['QSM_mwf_mimosa_R8_zsssl_sepnet.mat'],'x_para','x_dia','x_tot')

if is_save_nii
    nii_T1 = make_nii(sq((x_para)), voxel_size);
    save_nii(nii_T1,'mimosa_R8_x_para.nii');
    nii_T2 = make_nii(sq((x_dia)), voxel_size);
    save_nii(nii_T2,'mimosa__R8_x_dia.nii');
    nii_pd = make_nii(sq((x_tot)), voxel_size);
    save_nii(nii_pd,'mimosa_R8_x_tot.nii');
end