
%%
disp(['**************       There are ' num2str(size(ks_data,2)) ' Bvalue       *******************']);
disp('*****  DIMINF  *****    RO   CH   PE  SLC  AVG  CON  REP BDIR  **');
for j=1:size(ks_data,2)
    sizeks_data = [size(ks_data{j}),ones(1,8-size(size(ks_data{j}),2))];
    fprintf('ks_data{%2d}:         %5d%5d%5d%5d%5d%5d%5d%5d\n',j,sizeks_data);
end
disp('*****  DIMINF  *****    RO   CH   PE  SLC   FD  *****************');
fprintf('slice_ref:           %5d%5d%5d%5d%5d\n',[size(slice_ref),ones(1,5-size(size(slice_ref),2))]);
fprintf('ks_data_peoff:       %5d%5d%5d%5d\n',[size(ks_data_peoff),ones(1,4-size(size(ks_data_peoff),2))]);
fprintf('ppa_ref:             %5d%5d%5d%5d%5d\n',[size(ppa_ref),ones(1,5-size(size(ppa_ref),2))]);
fprintf('ppa_ref_peoff:       %5d%5d%5d%5d%5d\n',[size(ppa_ref_peoff),ones(1,5-size(size(ppa_ref_peoff),2))]);
fprintf('mshpc_data:          %5d%5d%5d%5d\n',[size(mshpc_data),ones(1,4-size(size(mshpc_data),2))]);
fprintf('mshppa_ref:          %5d%5d%5d%5d\n',[size(mshppa_ref),ones(1,4-size(size(mshppa_ref),2))]);
disp('*****  DIMINF  *****    PE   FD  ********************************');
fprintf('ks_data_rpflag:      %5d%5d\n',size(ks_data_rpflag));
fprintf('slice_ref_rpflag:    %5d%5d\n',size(slice_ref_rpflag));
fprintf('ks_data_peoff_rpflag:%5d%5d\n',size(ks_data_peoff_rpflag));
fprintf('ppa_ref_rpflag:      %5d%5d\n',size(ppa_ref_rpflag));
fprintf('ppa_ref_peoff_rpflag:%5d%5d\n',size(ppa_ref_peoff_rpflag));
fprintf('mshpc_data_rpflag:   %5d%5d\n',size(mshpc_data_rpflag));
fprintf('mshppa_ref_rpflag:   %5d%5d\n',size(mshppa_ref_rpflag));
disp('*****  DIMINF  *****    RO   PE  Nav  ***************************');
fprintf('ks_mask:             %5d%5d\n',size(ks_mask));
fprintf('navigator:           %5d%5d%5d\n',[size(navigator),ones(1,3-size(size(navigator),2))]);
disp('*****  DIMINF  *****    RO   CH  Noi  ***************************');
fprintf('noise:               %5d%5d%5d\n',[size(noise),ones(1,3-size(size(noise),2))]);
disp('*****  DIMINF  *****     1    1  ********************************');
fprintf('lMaxSlcNo:           %5d%5d\n',size(lMaxSlcNo));
fprintf('lMaxsegment:         %5d%5d\n',size(lMaxsegment));
disp('*****************************************************************');

%%
bval = readmatrix("/data/users/cyang/DICOM_YANGCHENG/NII/_STEs_2mmiso_PA_20260118122029_601.bval", "FileType","text");
% bval_str = "b" + string(bval(:).');
% bval = squeeze(bval_str);
size(bval)
% bval = ["b1000"];
% bval = ["b0","b1000","b1000","b1000","b1000","b1000","b1000","b1000","b1000"];

for ii = 1:size(ks_data,2)
    
    [RO,CH,PE,~,AverageNo,ContrastNo,RepeatNo,DirNo] = size(ks_data{1,ii});
    iks_data = ifftc(ks_data{1,ii},1);
    %arrShow(iks_data);
    size(ks_data{1,ii})

    % check if there are some useless data - only last dimension has data
    % check dimensions 1:DirNo-1
    useless_count = 0;
    for diridx = 1:DirNo-1
        temp_data = iks_data(:,:,:,:,:,1,1,1,diridx);
        if max(abs(temp_data(:)))<1e-6
            useless_count = useless_count + 1;
        end
    end
    
    if useless_count == DirNo - 1
        disp(['Dimensions 1:' num2str(DirNo-1) ' are empty, keeping only last dimension']);
        iks_data = iks_data(:,:,:,:,1,1,1,DirNo);
        DirNo = 1;
    else
        error(['Expected all dimensions 1:' num2str(DirNo-1) ' to be empty, but found ' num2str(useless_count) ' empty dimensions']);
    end
    disp(['Final DirNo is ' num2str(DirNo)]);
    iks_data = iks_data(:,:,:,:,1,1,1,1:DirNo); % remove Average, Contrast, Repeat

    rawdata = fftc(iks_data(RO/4+1:3*RO/4,:,:,:,:),1);% RO always double acqusition
    if strcmp(bval(ii),'b0')
        rawdata = permute(rawdata,[1,3,2,4]);   %ROk PE CH SLC
        disp("b0")
        disp(size(rawdata));
    else
        rawdata = permute(rawdata,[1,3,2,4,5]);   %ROk PE CH SLC DIR
        disp("DWI")
        size(rawdata)
    end
    k_rawdata{1,ii}=rawdata;
end

% save slice_ref
% save mbref:         slice_ref
% arrShow(slice_ref,'mbref')
[RO,CH,PE,SLC,FD] = size(slice_ref);
ik_slice_ref = ifftc(slice_ref,1);
mbref = fftc(ik_slice_ref(RO/4+1:3*RO/4,:,:,:,:),1);
% mbref = permute(mbref,[1,3,2,4,5]);
size(mbref)


% save ks_data_peoff
% save mbref_nav:     ks_data_peoff
% arrShow(ks_data_peoff,'mbref_nav')
[RO,CH,PE,SLC] = size(ks_data_peoff);
iks_data_peoff = ifftc(ks_data_peoff,1);
mbref_nav = fftc(iks_data_peoff(RO/4+1:3*RO/4,:,:,:),1);
% mbref_nav = permute(mbref_nav,[1,3,2,4]);
size(mbref_nav)

% save rawdata_nav:    mbref_nav
% arrShow(mbref_nav(:,:,:,1:63)+mbref_nav(:,:,:,64:end),'rawdata_nav')
AccZ =1;
rawdata_nav = zeros(RO/2,CH,PE,SLC/AccZ);
% rawdata_nav = permute(rawdata_nav,[1,3,2,4]);
for ii = 1:AccZ
    rawdata_nav = rawdata_nav+mbref_nav(:,:,:,1+(ii-1)*SLC/AccZ:ii*SLC/AccZ);
end
size(rawdata_nav)


% save undersampleing position record
% rawdata:ks_data_rpflag     rawdata_nav: ks_data_peoff_rpflag
rawdata_rpflag = ks_data_rpflag;
size(rawdata_rpflag)

rawdata_nav_rpflag = ks_data_peoff_rpflag;
size(rawdata_nav_rpflag)

% mbref: slice_ref_rpflag    
mbref_rpflag = slice_ref_rpflag;
size(mbref_rpflag)

% 1. slice_ref mbref
% 2. ks_data_peoff mbref_nav
% 3. ppa_ref
% 4. pparef_peoff

tic
% save(fullfile(ps.mat_p, "epi_dti.mat"),"k_rawdata","mbref","mbref_nav","rawdata_nav","rawdata_rpflag","rawdata_nav_rpflag","mbref_rpflag","-v7.3")
save(fullfile(ps.mat_p, "epi_dtd.mat"),"k_rawdata","mbref","mbref_nav","rawdata_nav","ppa_ref","ppa_ref_peoff",...
    "ppa_ref_peoff_rpflag","ppa_ref_rpflag","rawdata_rpflag","rawdata_nav_rpflag","mbref_rpflag","-v7.3")
toc

%%
