function [Img_Grappa] = simple_grappa(recon_spsg_sep_3d, k_pparef_ngc, rawdata_rpflag, Rg,idx_est, debug_level)

if debug_level >= 1
    fprintf("recon_spsg_sep_3d size: %s\n", mat2str(size(recon_spsg_sep_3d)))
    fprintf("k_pparef_ngc size: %s\n", mat2str(size(k_pparef_ngc)))
    fprintf("rawdata_rpflag size: %s\n", mat2str(size(rawdata_rpflag)))
end
    

iks_pparef = ifftc(k_pparef_ngc,1);
[RO_pparef, PE, CH, SLC] = size(k_pparef_ngc);
pparef_reshape = fftc(iks_pparef(RO_pparef/4+1:3*RO_pparef/4,:,:,:,:),1);

%% GRAPPA
% kspace_sens_pad     = padarray(kspace_sens_tmp_,floor(N_tmp/2)-size(kspace_sens_tmp_)/2); 
% sens_tmp            = crop(ifft2call(kspace_sens_tmp_),[N_sens(1)/2,N_sens(2),N_sens(3),N_sens(4)]);
% k_pparef_nav = crop(k_pparef_ngc,[pparef_dim(2),pparef_dim(2),pparef_dim(3),pparef_dim(4)]);
k_pparef_nav = crop(pparef_reshape,[PE,PE,CH,SLC]);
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

rawdata_nozeroposition = find(rawdata_rpflag);
dely = zeros(1,CH)+rem((rawdata_nozeroposition(1)-1),Rg);  % staggering amount between cycles in ky
subs = 0;                                       % 该值选为0，暂时还不理解其含义

[Img_Grappa] = grappa_2d(recon_spsg_sep_3d, k_pparef_nav(:,:,:,idx_est), Rx, Ry, num_acs, kernel_GRAPPA, lambda_tik, subs, delx, dely );

% for s = 1:SLC
%     disp(['GRAPPA:slice=',num2str((s-1)*nSLC+slice_cal)])
%     [Img_Grappa] = grappa_2d(k_recon_spsg_sep(:,:,:,s), k_pparef(:,:,:,(s-1)*nSLC+slice_cal), Rx, Ry, num_acs, kernel_GRAPPA, lambda_tik, subs, delx, dely );
%     I_GRAPPA_sep(:,:,:,s) = Img_Grappa;      %RO PE CH SLC
% end
if debug_level >= 1
    arrShow(sos(Img_Grappa,3))
end
end