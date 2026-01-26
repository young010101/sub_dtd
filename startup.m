%%
ps_matlab_tool = '/data/users/cyang/matlab_tools';
dir(ps_matlab_tool)
%%
ps_slice_grappa_code = fullfile(ps_matlab_tool, "Slice_grappa_code");
ps_ismrmrd = fullfile(ps_matlab_tool, "ismrmrd");
ps_ncigt_fil_v2 = fullfile(ps_matlab_tool, "ncigt_fil_v2/source_code/matlab/");

run("/data/users/cyang/repos/md-dmri/setup_paths.m")
addpath(genpath(ps_slice_grappa_code))
addpath(genpath(ps_ismrmrd))
addpath(genpath(ps_ncigt_fil_v2))

run("/data/users/cyang/src/bart/startup.m")

%%
ps = {};
ps.bp = '/data/users/cyang/dtd_subspace/0119_ngc';
ps.raw_p = fullfile("/data/users/cyang/RAWDATA_YANGCHENG/");
ps.h5_p = ps.raw_p;
% ps.h5_b0_p = fullfile(ps.h5_p, "b")
ps.mat_p = fullfile(ps.bp, 'DATA', 'brain', UIDnumber, 'MAT'); % <- actual input data
ps.nii_p = fullfile(ps.bp, 'DATA', 'brain', UIDnumber, 'NII');
ps.bart_p = fullfile(ps.bp, 'DATA', 'brain', UIDnumber, 'BART');
ps.ip = ps.mat_p;
ps.op = fullfile(ps.bp, 'processed', 'brain',  UIDnumber); % <- store output here
ps.zp = fullfile(ps.bp, 'tmp'); % <- store temporary files here

if ~exist(ps.ip, 'dir')
    mkdir(ps.ip);
end

%%
txt = fileread('../HIFIVIM/config.json');
cfg = jsondecode(txt);
lte_nii_ps = fullfile(cfg.dicom.dicom_nii, [cfg.dicom.LTE, cfg.dicom.nii_gz]);