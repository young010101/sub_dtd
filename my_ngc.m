function [k_mbref_ngc, k_pparef_ngc] = my_ngc(mbref, mbref_nav, rawdata_nav_rpflag, pparef, pparef_nav, pparef_nav_rpflag, debug_level)
% nquist ghost correction for data to slice grappa
% Parameter
%   mbref : data for slice grappa
%   mbref_nav : navigtor data for mbref nquiste ghost correction
%   rawdata_nav_rpflag : which slice actually has data, the same as mbref_nav_rpflag
%   pparef : data for grappa or sense or ecalib
%   pparef_nav : navigtor data for pparef nquiste ghost correction
% Return 
%   k mbref ngc
%   k pparef ngc

k_mbref = double(permute(mbref(:,:,:,:,1),[1,3,2,4]));       %RO PE CH SLC
k_pparef = double(permute(pparef(:,:,:,:,2),[1,3,2,4])); % RO PE CH SLC

k_mbref_nav = double(permute(mbref_nav,[1,3,2,4]));
k_pparef_nav = double(permute(pparef_nav,[1,3,2,4]));

if debug_level >= 1
    fprintf("k_mbref size: %s\n", mat2str(size(k_mbref)))
    fprintf("k_mbref_nav:  %s\n", mat2str(size(k_mbref_nav)))
    fprintf("k_pparef size: %s\n", mat2str(size(k_pparef)))
    fprintf("k_pparef_nav:  %s\n", mat2str(size(k_pparef_nav)))
    fprintf("rawdata_nav_rpflag size: %s\n", mat2str(size(rawdata_nav_rpflag)))
    fprintf("pparef_nav_rpflag size: %s\n", mat2str(size(pparef_nav_rpflag)))
end

% 找到data中不为0的位置
pparef_nozeroposition = find(pparef_nav_rpflag);
rawnav_nozeroposition = find(rawdata_nav_rpflag);

k_mbref_ngc = zeros(size(k_mbref));
k_pparef_ngc = zeros(size(k_pparef));
% ref data ngc
mbref_dim = size(k_mbref);
tic;
for ii=1:mbref_dim(4)
    k_pparef_ngc(:,pparef_nozeroposition,:,ii) = ngc_3nav(k_pparef(:,pparef_nozeroposition,:,ii), k_pparef_nav(:,pparef_nozeroposition,:,ii));%RO PE CH SLC
    k_mbref_ngc(:,rawnav_nozeroposition,:,ii) = ngc_3nav(k_mbref(:,rawnav_nozeroposition,:,ii), k_mbref_nav(:,circshift(rawnav_nozeroposition,-1,1),:,ii));%RO PE CH SLC
end
toc;

if debug_level >= 1
    as(sos(ifft2c(k_mbref),3), 'k_mbref')
    as(sos(ifft2c( k_mbref_ngc),3), 'k_mbref_ngc')
end

if debug_level >= 2
    as(sos(ifft2c(k_pparef),3), 'k_pparef')
    as(sos(ifft2c(k_pparef_ngc),3), 'k_pparef_ngc')
end
end