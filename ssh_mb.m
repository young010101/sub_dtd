% %% 在代码运行前的一些准备
% clear;
% close all;
% clc;
% warning off all

%% load data
b1k_data=k_rawdata{1};
% kw_data=b1k_data(:,:,:,:,[2,3,4,5]);

%% 数据整理
% 我们需要将数据变换到代码支持，将维度顺序变换成输入需要的
k_mbref = double(permute(mbref(:,:,:,:,1),[1,3,2,4,5]));       %RO PE CH SLC
k_pparef = double(permute(pparef(:,:,:,:,2),[1,3,2,4,5])); % RO PE CH SLC

k_rawdata_nav = double(permute(rawdata_nav,[1,3,2,4]));
k_mbref_nav = double(permute(mbref_nav,[1,3,2,4]));
k_pparef_nav = double(permute(pparef_nav,[1,3,2,4]));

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

% ref data ngc
for ii=1:nSLC*AccZ
    k_pparef_ngc(:,pparef_nozeroposition,:,ii) = ngc_3nav(k_pparef(:,pparef_nozeroposition,:,ii), k_pparef_nav(:,pparef_nozeroposition,:,ii));%RO PE CH SLC
    k_mbref_ngc(:,rawnav_nozeroposition,:,ii) = ngc_3nav(k_mbref(:,rawnav_nozeroposition,:,ii), k_mbref_nav(:,circshift(rawnav_nozeroposition,-1,1),:,ii));%RO PE CH SLC
end

% as(sos(ifft2c(k_mbref),3), 'k_mbref')
% as(sos(ifft2c( k_mbref_ngc),3), 'k_mbref_ngc')
% as(sos(ifft2c(k_pparef),3), 'k_pparef')
% as(sos(ifft2c(k_pparef_ngc),3), 'k_pparef_ngc')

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
for d = 1:1
 
    kwdata = double(b1k_data(:,:,:,:));   %RO PE CH SLC   
    k_rawdata_ngc = zeros(size(kwdata));
    
    for ii=1:nSLC
        k_rawdata_ngc(:,rawnav_nozeroposition,:,ii) = ngc_3nav(kwdata(:,rawnav_nozeroposition,:,ii), k_rawdata_nav(:,circshift(rawnav_nozeroposition,-1,1),:,ii));%RO PE CH SLC
    end

    % arrShow(sos(ifft2c(k_rawdata_ngc),3), "mb")
    ssh_data(:,:,:,:,d)=k_rawdata_ngc;
end

% ssh_pparef = k_pparef_ngc;
% ssh_mbref = k_mbref_ngc;
% ssh_dataflag = rawdata_rpflag;
% save('ssh_data_ngc','ssh_data','ssh_mbref','ssh_pparef','ssh_dataflag','-v7.3')
% save(fullfile(ps.ip, "b0.mat"),"k_rawdata_ngc")
%% 利用slicegrappa from GRAPPA Reconstruction Tools进行层间计算
% Slice-GRAPPA recon
disp('Quatitative Slice-GRAPPA recon from GRAPPA Reconstruction Tools');
kernel_sliceGrappa = [3,3];                    % kernel size of sliceGrappa
% 定义保存slicegrappa计算后结果的矩阵, 计算后的矩阵维度信息是CH,PE,RO,SLC
k_rawdata_nav = permute(k_rawdata_ngc,[3,2,1,4]);
k_mbref_nav = permute(k_mbref_ngc,[3,2,1,4]);
[RO PE CH SLC] = size(k_rawdata_ngc);
k_ngc = zeros([RO,PE,CH,20]);

for slice_cal = 31:SLC 
    % 计算感兴趣的某一层
    disp(['SG:slice=',num2str(slice_cal)])     %通过输出j,可以了解目前计算的是哪一层
    
    k_recon_spsg_sep = spsg(k_rawdata_nav(:,:,:,slice_cal), k_mbref_nav(:,:,:,slice_cal:nSLC:end), kernel_sliceGrappa);   %CH PE RO SLC
    % 去除位移并展示  
    % 变换到去除位移伪影函数的维度要求RO PE CH SLC
    k_recon_spsg_sep = permute(k_recon_spsg_sep,[3 2 1 4]);  %RO PE CH SLC
    % arrShow(squeeze(sos(ifft2c(k_recon_spsg_sep),3)),'求和方式sos：caipishift前');
    
    % CaipiShift
    recon_spsg_sep = zeros(RO,PE,CH,2); 
    for n = 1:AccZ
        slcInd = n;
        recon_spsg_sep(:,:,:,slcInd) = CaipiShift_K(k_recon_spsg_sep(:,:,:,slcInd),n-1,PhaseShiftBase); %RO PE CH SLC 初始图形右移交错，现在左移还原
    end 
    % as(sos(ifft2c(recon_spsg_sep),3),"recon_spsg_sep")

    k_ngc(:,:,:,slice_cal-30) = recon_spsg_sep(:,:,:,1);
    k_ngc(:,:,:,slice_cal-30+10) = recon_spsg_sep(:,:,:,2);

end
% Filepath = 'D:\MRI\DATA\20250720\ssh_6\';
% UIDnumber= num2str(d);
% FileType = '_ssh_dir.mat';
% FileName = [Filepath,UIDnumber,FileType];   
% save(FileName,'k_ngc','-v7.3')
% clear("k_ngc");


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

