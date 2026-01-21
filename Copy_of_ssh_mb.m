%%
help my_ngc
debug_level = 1;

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
%% load data
b1k_data=k_rawdata{1};
% kw_data=b1k_data(:,:,:,:,[2,3,4,5]);

%% 数据整理


% 读取数据维度
rawdata_dim = size(b1k_data(:,:,:,:,1));
mbref_dim = size(k_mbref);
pparef_dim = size(k_pparef);

rawdata_nozeroposition = find(rawdata_rpflag);


% 代码运行需要的一些参数，根据输入计算
AccZ = mbref_dim(4)/rawdata_dim(4);                             % slice reduction factor
Rg = rawdata_nozeroposition(2)-rawdata_nozeroposition(1);       % in-plane reduction factor
PhaseShiftBase = pi*2/(AccZ*Rg);                                % CaipiShift  
nSLC = rawdata_dim(4);                                          % number of rawdata's SLC

k_mbref_ngc = zeros(size(k_mbref));
k_pparef_ngc = zeros(size(k_pparef));

%找到mshpc_data中不为0的位置
pparef_nozeroposition = find(pparef_nav_rpflag);
rawnav_nozeroposition = find(rawdata_nav_rpflag);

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

%% rawdata ngc
k_rawdata_ngc = rawdata_ngc(b1k_data, k_rawdata_nav, rawdata_nav_rpflag, debug_level);
%% 利用slicegrappa from GRAPPA Reconstruction Tools进行层间计算
num_slice_recon = 2;
k_ngc = slice_grappa_recon(k_rawdata_ngc, k_mbref_ngc, AccZ, PhaseShiftBase, num_slice_recon);
if debug_level >= 1
    fprintf("k_ngc size: %s\n", mat2str(size(k_ngc)))
end
if debug_level >= 1
    [RO, PE, CH, SLC] = size(k_rawdata_ngc);
    recon_spsg_sep = zeros(RO,PE,CH,2);
    recon_spsg_sep(:,:,:,1) = k_ngc(:,:,:,1) ;
    recon_spsg_sep(:,:,:,2) = k_ngc(:,:,:,1+num_slice_recon);
end
%% GRAPPA
% kspace_sens_pad     = padarray(kspace_sens_tmp_,floor(N_tmp/2)-size(kspace_sens_tmp_)/2); 
% sens_tmp            = crop(ifft2call(kspace_sens_tmp_),[N_sens(1)/2,N_sens(2),N_sens(3),N_sens(4)]);
% k_pparef_nav = crop(k_pparef_ngc,[pparef_dim(2),pparef_dim(2),pparef_dim(3),pparef_dim(4)]);
k_pparef_nav = crop(pparef_reshape,[pparef_dim(2),pparef_dim(2),pparef_dim(3),pparef_dim(4)]);
% arrShow(sos(ifft2c(k_pparef_nav),3))
%定义函数grappa_2d所需的相关参数
kernel_GRAPPA = [5,5];                          % kernel size of Grappa, use odd grappa kernel size
Rx = 1;                                         % accl in kx
Ry = Rg;                                         % accl in ky
lambda_tik = 1e8;                              % tikhonov reg parameter for kernel calibration
num_acs = size(squeeze(k_pparef_nav(:,:,1,1)));       % acs region size   
num_acs = [num_acs(1)-2, num_acs(2)-2];         %
delx = zeros(1,CH);                             % staggering amount between cycles in kx
%由于欠采顺序不是固定的(可能10010010000000;0100100100000000等)，所以我们用dely标记
dely = zeros(1,CH)+rem((rawdata_nozeroposition(1)-1),Rg);  % staggering amount between cycles in ky
subs = 0;                                       % 该值选为0，暂时还不理解其含义

[Img_Grappa] = grappa_2d(recon_spsg_sep(:,:,:,1), k_pparef_nav(:,:,:,35), Rx, Ry, num_acs, kernel_GRAPPA, lambda_tik, subs, delx, dely );

% for s = 1:SLC
%     disp(['GRAPPA:slice=',num2str((s-1)*nSLC+slice_cal)])
%     [Img_Grappa] = grappa_2d(k_recon_spsg_sep(:,:,:,s), k_pparef(:,:,:,(s-1)*nSLC+slice_cal), Rx, Ry, num_acs, kernel_GRAPPA, lambda_tik, subs, delx, dely );
%     I_GRAPPA_sep(:,:,:,s) = Img_Grappa;      %RO PE CH SLC
% end
% arrShow(sos(Img_Grappa,3))

