function [k_rawdata_ngc] = rawdata_ngc(b1k_data, k_rawdata_nav, rawdata_nav_rpflag, debug_level)

if debug_level >= 1
    fprintf("b1k_data size: %s\n", mat2str(size(b1k_data)))
    fprintf("k_rawdata_nav size: %s\n", mat2str(size(k_rawdata_nav)))
    fprintf("rawdata_nav_rpflag size: %s\n", mat2str(size(rawdata_nav_rpflag)))
end

rawdata_dim = size(b1k_data(:,:,:,:,1));
nSLC = rawdata_dim(4);                                          % number of rawdata's SLC

rawnav_nozeroposition = find(rawdata_nav_rpflag);

 
kwdata = double(b1k_data(:,:,:,:));   %RO PE CH SLC   
k_rawdata_ngc = zeros(size(kwdata));

for ii=1:nSLC
    k_rawdata_ngc(:,rawnav_nozeroposition,:,ii) = ngc_3nav(kwdata(:,rawnav_nozeroposition,:,ii), k_rawdata_nav(:,circshift(rawnav_nozeroposition,-1,1),:,ii));%RO PE CH SLC
end


if debug_level >= 1
    fprintf("k_rawdata_ngc size: %s\n", mat2str(size(k_rawdata_ngc)))
    as(sos(ifft2c(kwdata),3), "k_rawdata before ngc")
    as(sos(ifft2c(k_rawdata_ngc),3), "k_rawdata_ngc")
end

% ssh_pparef = k_pparef_ngc;
% ssh_mbref = k_mbref_ngc;
% ssh_dataflag = rawdata_rpflag;
% save('ssh_data_ngc','ssh_data','ssh_mbref','ssh_pparef','ssh_dataflag','-v7.3')
% save(fullfile(ps.ip, "b0.mat"),"k_rawdata_ngc")

end