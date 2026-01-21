function k_ngc = slice_grappa_recon(k_rawdata_ngc, k_mbref_ngc, AccZ, PhaseShiftBase, num_slice, debug_level)

if debug_level >= 1
    disp('Entering slice_grappa_recon function...');
    disp(['Input k_rawdata_ngc size: ' mat2str(size(k_rawdata_ngc))]);
    disp(['Input k_mbref_ngc size: ' mat2str(size(k_mbref_ngc))]);
    disp(['AccZ: ' num2str(AccZ)]);
    disp(['PhaseShiftBase: ' num2str(PhaseShiftBase)]);
    disp(['num_slice: ' num2str(num_slice)]);
end
    

% AccZ todo
rawdata_dim = size(k_rawdata_ngc);
nSLC = rawdata_dim(4); 
%% 利用slicegrappa from GRAPPA Reconstruction Tools进行层间计算
% Slice-GRAPPA recon

disp('Quatitative Slice-GRAPPA recon from GRAPPA Reconstruction Tools');
kernel_sliceGrappa = [3,3];                    % kernel size of sliceGrappa
% 定义保存slicegrappa计算后结果的矩阵, 计算后的矩阵维度信息是CH,PE,RO,SLC
k_rawdata_nav = permute(k_rawdata_ngc,[3,2,1,4]);
k_mbref_nav = permute(k_mbref_ngc,[3,2,1,4]);
[RO, PE, CH, SLC] = size(k_rawdata_ngc);
k_ngc = zeros([RO,PE,CH,num_slice]);

start_slice = SLC-num_slice+1;
for slice_cal = start_slice:SLC 
    % 计算感兴趣的某一层
    fprintf('SG:slice=%d,%d\n',slice_cal, slice_cal+nSLC)     %通过输出j,可以了解目前计算的是哪一层
    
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

    k_ngc(:,:,:,slice_cal-start_slice+1) = recon_spsg_sep(:,:,:,1);
    k_ngc(:,:,:,slice_cal-start_slice+1+num_slice) = recon_spsg_sep(:,:,:,2);

end
% Filepath = 'D:\MRI\DATA\20250720\ssh_6\';
% UIDnumber= num2str(d);
% FileType = '_ssh_dir.mat';
% FileName = [Filepath,UIDnumber,FileType];   
% save(FileName,'k_ngc','-v7.3')
% clear("k_ngc");
end