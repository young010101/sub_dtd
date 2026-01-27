%%
help my_ngc
debug_level = 0;

% 我们需要将数据变换到代码支持，将维度顺序变换成输入需要的
k_mbref = double(permute(mbref(:,:,:,:,1),[1,3,2,4,5]));       %RO PE CH SLC
k_pparef = double(permute(pparef(:,:,:,:,2),[1,3,2,4,5])); % RO PE CH SLC

k_mbref_nav = double(permute(mbref_nav,[1,3,2,4]));
k_pparef_nav = double(permute(pparef_nav,[1,3,2,4]));

k_rawdata_nav = double(permute(rawdata_nav,[1,3,2,4]));
%%
[k_mbref_ngc, k_pparef_ngc] = my_ngc(mbref, mbref_nav, rawdata_nav_rpflag, pparef, pparef_nav, pparef_nav_rpflag, debug_level);

if debug_level
    disp(size(k_mbref_ngc))
    disp(size(k_pparef_ngc))
end
%% load data and iterate over all b-values
num_b = numel(k_rawdata);
mbref_dim = size(k_mbref);
pparef_dim = size(k_pparef);

% k_mbref_ngc = zeros(size(k_mbref));
% k_pparef_ngc = zeros(size(k_pparef));

%找到mshpc_data中不为0的位置
pparef_nozeroposition = find(pparef_nav_rpflag);
rawnav_nozeroposition = find(rawdata_nav_rpflag);
rawdata_nozeroposition = find(rawdata_rpflag);

k_rawdata_ngc = cell(1, num_b);
k_ngc_all = cell(1, num_b);
Img_Grappa_all = cell(1, num_b);

t0 = tic;
lastPct = -1;
for bidx = 1:num_b
    % --- your work ---
    pct = floor(100*bidx/num_b);
    if pct ~= lastPct && (mod(pct,1)==0)  % 1%
        fprintf('\rProgress: %3d%% | %d/%d | elapsed %.1fs', pct, bidx, num_b, toc(t0));
        lastPct = pct;
    end

    bdata = k_rawdata{bidx};

    % 读取数据维度
    rawdata_dim = size(bdata(:,:,:,:,1));

    % 代码运行需要的一些参数，根据输入计算
    AccZ = mbref_dim(4)/rawdata_dim(4);                           % slice reduction factor
    Rg = rawdata_nozeroposition(2)-rawdata_nozeroposition(1);     % in-plane reduction factor
    PhaseShiftBase = pi*2/(AccZ*Rg);                              % CaipiShift  
    nSLC = rawdata_dim(4);                                        % number of rawdata's SLC

    % rawdata ngc
    k_rawdata_ngc{bidx} = rawdata_ngc(bdata, k_rawdata_nav, rawdata_nav_rpflag, debug_level);

    % slice-grappa reconstruction for this b-value
    num_slice_recon = 2;
    k_ngc_all{bidx} = slice_grappa_recon(k_rawdata_ngc{bidx}, k_mbref_ngc, AccZ, PhaseShiftBase, num_slice_recon, debug_level);
    
    [RO, PE, CH, SLC] = size(k_rawdata_ngc{bidx});
    % recon_spsg_sep = zeros(RO,PE,CH,2);
    % recon_spsg_sep(:,:,:,1) = k_ngc_all{bidx}(:,:,:,1) ;
    % recon_spsg_sep(:,:,:,2) = k_ngc_all{bidx}(:,:,:,1+num_slice_recon);
    
    if debug_level >= 1
        fprintf("bidx %d k_ngc size: %s\n", bidx, mat2str(size(k_ngc_all{bidx})))
    end

    idx_est = nSLC - num_slice_recon + 1;

    Img_Grappa_all{bidx} = simple_grappa(k_ngc_all{bidx}(:,:,:,1), k_pparef_ngc, rawdata_rpflag, Rg, idx_est, debug_level);
end
%%
k_ngc_all_1 = k_ngc_all{1}(:,:,:,1);
size(k_ngc_all_1)
k_ngc_all_1_permute = permute(k_ngc_all_1, [1 2 4 3]);
% as(k_ngc_all_1_permute)
% k_cc = bart('cc -p16 -A -S', k_ngc_all_1_permute);
k_cc = k_ngc_all_1_permute;
% as(ifft2c(k_cc))
% as(sos(ifft2c(k_cc)))
% as(abs(k_cc))
mbref_cc = k_cc;


iks_pparef = ifftc(k_pparef_ngc,1);
[RO_pparef, PE, CH, SLC] = size(k_pparef_ngc);
k_pparef_ngc_reshape = fftc(iks_pparef(RO_pparef/4+1:3*RO_pparef/4,:,:,:,:),1);
size(k_pparef_ngc_reshape)
k_pparef_permuted = permute(k_pparef_ngc_reshape, [1 2 4 3]);
k_pparef_34 = k_pparef_permuted(:,:,idx_est, :);
% k_pparef_cc = bart('cc -p16 -A -S', k_pparef_34);
k_pparef_cc = k_pparef_34;
% as(sos(ifft2c(k_pparef_cc),4))
acs = k_pparef_cc;

[RO_acs,  PE_acs,  S,  C ] = size(acs);
[RO_full, PE_full, S2, Nc] = size(mbref_cc);

assert(S == S2, 'S dimension must match between acs and mbref.');
assert(C == Nc, 'Number of coils in acs and mbref must match.');

out = mbref_cc;   % copy

ro0 = floor((RO_full - RO_acs)/2) + 1;   % MATLAB 1-based
pe0 = floor((PE_full - PE_acs)/2) + 1;

out(ro0:ro0+RO_acs-1, pe0:pe0+PE_acs-1, :, :) = acs;


sens = bart('ecalib -m1', out);
% as(sens)

tmp =bart('pics -S -l2 -r0.001 -i 10', k_cc, sens);
as(tmp);
%%
odd_lin = k_ngc_all{1}(:,51,1,1,1);
even_lin = k_ngc_all{1}(:,52,1,1,1);
size(odd_lin)
all(odd_lin(:)<1e-6)
all(even_lin(:)<1e-6)
size(k_ngc_all{1})
% as(sos(ifft2c(bdata(:,:,:,1)),3),'bdata before grappa')
% as(sos(ifft2c(k_rawdata_ngc{bidx}),3),'before slice grappa')
% as(sos(ifft2c(k_mbref_ngc), 3), 'k_mbref_ngc')
% as(sos(ifft2c(k_ngc_all{bidx}),3),'before grappa')
% as(sos(ifft2c(recon_spsg_sep(:,:,:,1)),3),"")
% fprintf("Img_Grappa_all size: %s\n", mat2str(size(Img_Grappa_all)));
% fprintf("Img_Grappa_all{1} size: %s\n", mat2str(size(Img_Grappa_all{1})));
% Img_Grappa_all_1 = Img_Grappa_all{1};
% as(sos(Img_Grappa_all_1, 3), "Img_Grappa_all")
as(sos(Img_Grappa_all{1}, 3), "Img_Grappa_all 1")
as(sos(Img_Grappa_all{2}, 3), "Img_Grappa_all 2")
as(sos(Img_Grappa_all{3}, 3), "Img_Grappa_all 3")
% all(abs(Img_Grappa_all_1(:)) < 1e-6)
iks_pparef = ifftc(k_pparef_ngc,1);
[RO_pparef, PE, CH, SLC] = size(k_pparef_ngc);
k_pparef_ngc_reshape = fftc(iks_pparef(RO_pparef/4+1:3*RO_pparef/4,:,:,:,:),1);
save(fullfile(ps.mat_p, "ngc_slice_grappa_data.mat"), "Img_Grappa_all", "k_pparef_ngc_reshape")
save(fullfile(ps.mat_p, "k_ngc_all.mat"), "k_ngc_all", "-v7.3")
% s = cellfun(@(x) sum(sos(x, 3), 'all'), Img_Grappa_all);
% Get size of first sos-combined image
tmp_first = sos(Img_Grappa_all{1});
dim_concat = [size(tmp_first), num_b];
s = zeros(num_b, 1);
concat_m = zeros(dim_concat);
for bidx = 1:num_b
    tmp = sos(Img_Grappa_all{bidx});
    s(bidx) = tmp(50,50);
    concat_m(:,:,bidx) = tmp;
end
as(concat_m);
plot(abs(s), '-o');
xlabel('idx'); ylabel('sum(C{idx}(:))'); grid on;

base = string(cfg.paths.base);

prefix = cfg.dicom.dicom_nii;
name_STEs = cfg.dicom.STEs;
refInfoPath = fullfile(prefix, [name_STEs,'.nii.gz']);
refInfo = niftiinfo(refInfoPath);  
[n_x, n_y, n_b] = size(concat_m);
concat_m_reshape = reshape(concat_m, n_x, n_y, 1, n_b);
refInfo.ImageSize = size(concat_m_reshape);
refInfo.Datatype = 'single';
if ~exist(ps.nii_p, 'dir')
    mkdir(ps.nii_p);
end
niftiwrite(single(concat_m_reshape), fullfile(ps.nii_p, 'out.nii'), refInfo, ...
    'Compressed', false);    

bval = readmatrix(fullfile(cfg.paths.raw_stes, "bval.bval"), "FileType","text");
bval = bval(:,1);

plot(bval, abs(s), 'o')
as(concat_m_reshape)
%% save slice
if ~exist(ps.ip, 'dir')
    mkdir(ps.ip);
end

num_slc = 35;
size(k_mbref_ngc)
mbref_slc = k_mbref_ngc(:,:,:,num_slc);

[RO_pparef,~,~,~,~] = size(k_pparef_ngc);
size(k_pparef_ngc)
iks_pparef = ifftc(k_pparef_ngc,1);
pparef_reshape = fftc(iks_pparef(RO_pparef/4+1:3*RO_pparef/4,:,:,:,:),1);
size(pparef_reshape)
pparef_slc = pparef_reshape(:,:,:,num_slc);

save(fullfile(ps.ip, "mbref_pparef_ngc_slc.mat"), "mbref_slc", "pparef_slc")

% save full
save(fullfile(ps.ip, "mbref_pparef_ngc.mat"), "k_mbref_ngc", "pparef_reshape")

if ~exist(ps.bart_p, 'dir')
    mkdir(ps.bart_p);
end

writecfl(fullfile(ps.bart_p, "k_mbref_ngc"), k_mbref_ngc)
writecfl(fullfile(ps.bart_p, "pparef_reshape"), k_pparef_ngc)

%%
phan_dtd_recon_2basis = readcfl(fullfile(ps.bart_p, "phan_dtd_recon_2basis"));
size(phan_dtd_recon_2basis)
as(phan_dtd_recon_2basis)

%%
ps_in = cfg.dicom.dicom_nii;
ps_out = ps.nii_p;
[lte_slc_34, fn_lte_slc_34] = get_slice(ps_in, ps_out, cfg.dicom.LTE,34,1);
[stes_slc_34, fn_stes_slc_34] = get_slice(ps_in, ps_out, cfg.dicom.STEs,34,1);
max(abs(slice34(:) - lte_slc_34(:)))
%%
as(lte_slc_34)
as(stes_slc_34)
%% get info
full_fn_lte_slc_34 = fullfile(ps.nii_p, fn_lte_slc_34);
info_lte = niftiinfo(full_fn_lte_slc_34);
read_lte = niftiread(full_fn_lte_slc_34);

lte_full_file = fullfile(ps_in, [cfg.dicom.LTE, cfg.dicom.nii_gz]);
read_lte_full = niftiread(lte_full_file);
as(read_lte_full);
read_lte_full_slc34 = read_lte_full(:,:,34,1);
max(read_lte_full_slc34(:))

full_fn_stes_sub_2basis_slc_34 = fullfile(ps.nii_p, 'in_vivo_dtd_recon_2basis_real.nii.gz');
info_sub = niftiinfo(full_fn_stes_sub_2basis_slc_34);
read_stes = niftiread(full_fn_stes_sub_2basis_slc_34);
read_stes_rot180 = rot90(read_stes, 2);
as(read_stes_rot180)
size(read_stes_rot180)
read_stes_rot180_first_b = read_stes_rot180(:,:,:,1);
max(read_stes_rot180_first_b(:))

path_input = ps.nii_p;
path_output = ps.nii_p;
fn_pref = 'in_vivo_dtd_recon_2basis_real';
lte_bval_ps = fullfile(path_input, [fn_pref, '.bval']);
lte_bval = readmatrix(lte_bval_ps, "FileType","text");
lte_bvec_ps = fullfile(path_input, [fn_pref, '.bvec']);
lte_bvec = readmatrix(lte_bvec_ps, "FileType","text");
fn_slc = [fn_pref, '_rot180_norm'];
writematrix(lte_bvec, fullfile(path_output, [fn_slc '.bvec']), 'FileType','text')
writematrix(lte_bval, fullfile(path_output, [fn_slc '.bval']), 'FileType','text')
% niftiwrite(read_stes_rot180, fullfile(path_input, [fn_slc, '.nii.gz']), info_sub)
% todo: fix magic number
niftiwrite(read_stes_rot180 * 1759 / max(read_stes_rot180(:)), fullfile(path_input, [fn_slc, '.nii.gz']), info_sub)

stes_tran_full_file = fullfile(ps_in, [cfg.dicom.STEs, cfg.dicom.nii_gz]);
read_stes_tran_full = niftiread(stes_tran_full_file);
as(read_stes_tran_full);
read_stes_tran_full_slc34 = read_stes_tran_full(:,:,34,1);
max(read_stes_tran_full_slc34(:))

%%
[lte_slc_37, fn_lte_slc_37] = get_slice(ps_in, ps_out, cfg.dicom.LTE,37,1);
[stes_slc_37, fn_stes_slc_37] = get_slice(ps_in, ps_out, cfg.dicom.STEs,37,1);
[ste_slc_37, fn_ste_slc_37] = get_slice(ps_in, ps_out, cfg.dicom.STE,37,1);

%%
histogram(stes_slc_37(:))
histogram(lte_slc_37(:))
histogram(read_stes_rot180(:))

%%
p_fn = elastix_p_write(elastix_p_affine(200), fullfile('/tmp/elastix/', 'p.txt'));
