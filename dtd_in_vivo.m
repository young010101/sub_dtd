%%
% Connect to data

% Set options
opt = mdm_opt;
opt.do_overwrite = 1;
opt.verbose      = 1;

b_delta_lte = 1;
b_delta_ste = 0;

% Load linear and spherical data
f = @(nii_fn, b_delta) mdm_s_from_nii(fullfile(ps.nii_p, nii_fn), b_delta);

s = {...
    % f('in_vivo_dtd_recon_2basis_real_rot180.nii.gz', b_delta_ste), ...
    f(['in_vivo_dtd_recon_2basis_real_rot180_norm','.nii.gz'], b_delta_ste), ...
    f([fn_lte_slc_37,'.nii.gz'], b_delta_lte)};

% Merge into one file
s = mdm_s_merge(s, ps.op, 'FWF_invivo', opt);

% Also make a powder-averaged data set for visualization
% s.xps = rmfield(s.xps, 's_ind');
% s_pa = mdm_s_powder_average(s, ps.op, opt);
%%
niftiinfo(fullfile(ps.op, 'FWF_invivo.nii.gz'))
fwf_invivo = niftiread(fullfile(ps.op, 'FWF_invivo.nii.gz'));
as(fwf_invivo)
size(fwf_invivo)
max(fwf_invivo(:))
%%
% Smooth the data a bit
opt.filter_sigma = 0.6;

% Do covariance analysis using all of the data
tic;
dtd_gamma_pipe(s, ps.op, opt);
% dtd_codivide_pipe(s, ps.op, opt);
toc;

%%
b_keep = [0 0.1 0.7 1.4 2.0] * 1e9;
% keep = ismember(s.xps.b, b_keep);
tol = 5e6;

B = s.xps.b(:);
keep = any(abs(B - b_keep) <= tol, 2);

disp([keep s.xps.b/1e9]);

op = ps.op;
s_sel = mdm_s_subsample(s, s.xps.b < 1.1e9, op, opt);

tic;
dtd_gamma_pipe(s_sel, ps.op, opt);
% dtd_codivide_pipe(s, ps.op, opt);
toc;