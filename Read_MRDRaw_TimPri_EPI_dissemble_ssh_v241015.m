%% The mapping between DHL and MRD_header 
% DHL                             value   MRD_header(ISMRMRD_)                                              
%                                 1      ACQ_FIRST_IN_ENCODE_STEP1
%                                 2      ACQ_LAST_IN_ENCODE_STEP1
% DHL_FIRST_LINE_SPE              3      ACQ_FIRST_IN_ENCODE_STEP2                       
% DHL_LAST_LINE_SPE               4      ACQ_LAST_IN_ENCODE_STEP2                        
%                                 5      ACQ_FIRST_IN_AVERAGE
%                                 6      ACQ_LAST_IN_AVERAGE
% DHL_FIRST_LINE_SLICE            7      ACQ_FIRST_IN_SLICE                              
% DHL_LAST_LINE_SLICE             8      ACQ_LAST_IN_SLICE                               
%                                 9      ACQ_FIRST_IN_CONTRAST
%                                10      ACQ_LAST_IN_CONTRAST
%                                11      ACQ_FIRST_IN_PHASE 
%                                12      ACQ_LAST_IN_PHASE
%                                13      ACQ_FIRST_IN_REPETITION
%                                14      ACQ_LAST_IN_REPETITION
%                                15      ACQ_FIRST_IN_SET 
%                                16      ACQ_LAST_IN_SET
% DHL_FIRST_LINE_SECTION         17      ACQ_FIRST_IN_SEGMENT 
% DHL_LAST_LINE_SECTION          18      ACQ_LAST_IN_SEGMENT 
% DHL_NOISE_SCAN                 19      ACQ_IS_NOISE_MEASUREMENT                        
% DHL_PPA_REFLINE                20      ACQ_IS_PARALLEL_CALIBRATION                     
%                                21      ACQ_IS_PARALLEL_CALIBRATION_AND_IMAGING         
% DHL_READOUT_REVERSION          22      ACQ_IS_REVERSE                                  
% DHL_NAVIGATOR                  23      ACQ_IS_NAVIGATION_DATA                          
% DHL_PHASE_CORRECTION           24      ACQ_IS_PHASECORR_DATA                           
% DHL_LAST_LINE_ACQ              25      ACQ_LAST_IN_MEASUREMENT                         
%                                26      ACQ_IS_HPFEEDBACK_DATA 
%                                27      ACQ_IS_DUMMYSCAN_DATA 
% DHL_FEEDBACK                   28      ACQ_IS_RTFEEDBACK_DATA                          
%                                29      ACQ_IS_SURFACECOILCORRECTIONSCAN_DATA
%                                30      ACQ_IS_PHASE_STABILIZATION_REFERENCE
%                                31      ACQ_IS_PHASE_STABILIZATION
% DHL_IMG_DATA                    32      DHL_IMG_DATA
% DHL_EPI_RAMPSAMPLING            33      DHL_EPI_RAMPSAMPLING
% DHL_EPI_PHASE_CORRECTION_PEOFF  34      DHL_EPI_PHASE_CORRECTION_PEOFF
% DHL_EPI_SELF_NAVIGATOR          35      DHL_EPI_SELF_NAVIGATOR
% DHL_EPI_IMG_DATA                36      DHL_EPI_IMG_DATA
% DHL_EPI_IMG_PCDATA              37      DHL_EPI_IMG_PCDATA
% DHL_EPI_NAV_DATA                38      DHL_EPI_NAV_DATA
% DHL_EPI_NAV_PCDATA              39      DHL_EPI_NAV_PCDATA
% DHL_EPI_VOLOME_END              40      DHL_EPI_VOLOME_END
% DHL_EPI_FB_REPEAT               41      DHL_EPI_FB_REPEAT
% DHL_EPI_SLICE_REF               42      DHL_EPI_SLICE_REF
% DHL_EPI_CHANNEL_COMPRESS        43      DHL_EPI_CHANNEL_COMPRESS
% DHL_EPI_ADDITION_DATA           44      DHL_EPI_ADDITION_DATA
% DHL_EPI_ARBROSAMPLING           45      DHL_EPI_ARBROSAMPLING
% DHL_EPI_MSHPPA                  46      DHL_EPI_MSHPPA
% DHL_SHARE_LINE                  47      DHL_SHARE_LINE
% DHL_FREQUENCY_CORRECTION        48      DHL_FREQUENCY_CORRECTION
% DHL_MRS_PRESCAN                 49      DHL_MRS_PRESCAN
% DHL_MOTION_DETECTION            50      DHL_MOTION_DETECTION
% DHL_MOTION_DETECTION_POSITION   51      DHL_MOTION_DETECTION_POSITION
% DHL_SPECTRUM_DATA               52      DHL_SPECTRUM_DATA
%                                 53      ACQ_COMPRESSION1
%                                 54      ACQ_COMPRESSION2
%                                 55      ACQ_COMPRESSION3
%                                 56      ACQ_COMPRESSION4 
% DHL_WAV_REF_ACS                 57      ACQ_USER1                                       
% DHL_WAV_REF_Py                  58      ACQ_USER2                                       
% DHL_WAV_REF_PyWav               59      ACQ_USER3                                       
% DHL_WAV_REF_Pz                  60      ACQ_USER4                                       
% DHL_WAV_REF_PzWav               61      ACQ_USER5                                       
%                                 62      ACQ_USER6
%                                 63      ACQ_USER7
%                                 64      ACQ_USER8  

% ！以下代码均认为数值无超逸问题
%% RampSampling parameters and ReceiveGain 
% RampSampling parameters:                         
% RampSampling              MRD_header.encoding.trajectoryDescription.identifier 

% etl                       MRD_header.encoding.trajectoryDescription.userParameterLong(1).value
% numberofNavigators        MRD_header.encoding.trajectoryDescription.userParameterLong(2).value

% rampUpTime                MRD_header.encoding.trajectoryDescription.userParameterLong(3).value
% rampDownTime              MRD_header.encoding.trajectoryDescription.userParameterLong(4).value
% flatTopTime               MRD_header.encoding.trajectoryDescription.userParameterLong(5).value

% acqDelayTime              MRD_header.encoding.trajectoryDescription.userParameterLong(6).value

% AdcTotalNumber            MRD_header.encoding.trajectoryDescription.userParameterLong(7).value
% RegridNumber              MRD_header.encoding.trajectoryDescription.userParameterLong(8).value


% GroGradAmp_mT_m           MRD_header.encoding.trajectoryDescription.userParameterDouble(1).value
% AdcStartTime_us           MRD_header.encoding.trajectoryDescription.userParameterDouble(2).value
% dwellTime                 MRD_header.encoding.trajectoryDescription.userParameterDouble(3).value


% you don't need to care about ReceiveGain,just telling you if your data has a gain problem
% in case that you notice the difference in data between .raw and .h5 
% ReceiveGain:              acq.head.idx.user(8)
%% open h5 file and record necessary information
% clear;
% clc;
tic
% choose if Regrid_Ramp 1:do 0:undo
Regrid_Ramp = 1;
% choose isplot: 0 show nothing;1 show obj_traj and acq_traj
isplot = 0;

% Filepath = '/data/users/cyang/20251212_195625_YANG CHENG_227';
% UIDnumber= '/13_b0_1.4mmiso_PA';
% FileType = '/UID_7582925538894129833_b0_1.4mmiso_PA.h5';

% UIDnumber= '/15_LTE_1.4mmiso_PA';
% FileType = '/UID_7582925538894130297_LTE_1.4mmiso_PA.h5';

Filepath = '/data/users/cyang/RAWDATA_YANGCHENG';
% UIDnumber = '3_b0_2mmiso_AP';
UIDnumber = '6_STEs_2mmiso_PA';
% FileType = 'UID_7596516340132457182_b0_2mmiso_AP.h5';
FileType = 'UID_7596516340132457727_STEs_2mmiso_PA.h5';

FileName = fullfile(Filepath,UIDnumber,FileType);
% UIDNo_position = strfind(FileName,'_');
% UIDnumber = ['UID',FileName(UIDNo_position(1)+1:UIDNo_position(2)-1)];
dset = ismrmrd.Dataset(FileName);
%读取所有数据
acq = dset.readAcquisition();
%记录总的数据行数
nacq = dset.getNumberOfAcquisitions();
% 读取并保存MRD header即三级协议
MRD_xml = dset.readxml();
MRD_header = ismrmrd.xml.deserialize(MRD_xml);
RampSampling = MRD_header.encoding.trajectoryDescription.identifier; 

% [obj_traj,acq_traj,reg_num,acq_num] = RampSampling_Regrid2(MRD_header.encoding.trajectoryDescription,1);

% 借助xml2struct的方法，缺点：略复杂；优点：可以随意定义转换后的名称，而无需遵守MRD标准
% MRD_xml_name = strcat(FileName(1:strfind(FileName,'.h5')-1),'.xml');
% fprintf('*** Read UIH protocol of %s \n', FileName);
% fid_xml = fopen(MRD_xml_name,'w');
% fwrite(fid_xml,MRD_xml);
% fclose(fid_xml);
% MRD_header2 = xml2struct(MRD_xml_name);
% str_regridding = MRD_header2.ismrmrdHeader.encoding.trajectoryDescription.identifier.Text;
%%
if(strcmp(RampSampling,'ConventionalEPI'))
	is_regridding = 1; 
else
	is_regridding = 0;
end
%%
% prepare obj_traj,acq_traj for interp1 later. 
% isplot: 0 show nothing;1 show obj_traj and acq_traj
% isplot = 1;
if (is_regridding)
    % 提取所需数值
    for L = 1:size(MRD_header.encoding.trajectoryDescription.userParameterLong,2)
        temp = MRD_header.encoding.trajectoryDescription.userParameterLong(L);
        if strcmp(temp.name,'rampUpTime')
            ramp_time_tot = temp.value; %梯度爬升总时间
%         elseif strcmp(temp.name,'flatTopTime')
%             flat_time = temp.value;
%         elseif strcmp(temp.name,'AdcTotalNumber')
%             acq_num = temp.value;
        elseif strcmp(temp.name,'RegridNumber')
            reg_num = temp.value;       %目标均匀网格的点数
        end
    end
    for D = 1:size(MRD_header.encoding.trajectoryDescription.userParameterDouble,2)
        temp = MRD_header.encoding.trajectoryDescription.userParameterDouble(D);
%         if strcmp(temp.name,'GroGradAmp_mT_m')
%             gr_max = temp.value;
        if strcmp(temp.name,'AdcStartTime_us')
            acq_start = temp.value;     %?acq_start表示前面那一段空的时间 
        elseif strcmp(temp.name,'dwellTime')
            dwelltime = temp.value;     %ADC采样间隔时间
        end
    end
    % 自动查看记录traj的位置
    traj_index = nacq-1;
    acq_traj = acq.traj{traj_index};
    while (size(acq_traj,1)==0)    %跳过空数据，向前找到不为0的数据再跳出
        traj_index = traj_index-1;
        acq_traj = acq.traj{traj_index};
    end 
    acq_num = size(acq_traj,2); 
%     reg_num = MRD_header.encoding.trajectoryDescription.userParameterLong(4).value;
    % define obj_traj
    obj_traj = zeros(1,reg_num,'single');

    % According to two situations, to choose right interpolation
    % Of course, we can also use a straight line interpolation when reg_num<acq_num
    if reg_num<acq_num
%         acq_start = MRD_header.encoding.trajectoryDescription.userParameterDouble(2).value;     % us
%         ramp_time_tot = MRD_header.encoding.trajectoryDescription.userParameterLong(1).value;   % us 
%         dwelltime = MRD_header.encoding.trajectoryDescription.userParameterDouble(3).value;     % us
        % get number of ramp and flat（计算斜坡核平台区域点数）
        ramp_num = round((ramp_time_tot-acq_start)/dwelltime); 
        flat_num = acq_num-ramp_num*2;

        % 计算obj_traj
        deltak = acq_traj(end/2)-acq_traj(end/2-1); % 计算k空间步长
        reg_ramp_num = (reg_num-flat_num)/2; %斜坡点数
        obj_traj(1:reg_ramp_num) = acq_traj(ramp_num+1)+(-reg_ramp_num:-1)*deltak; %非均匀采样，保证deltak不变
        obj_traj(reg_ramp_num+1:reg_ramp_num+flat_num) = acq_traj(ramp_num+1:ramp_num+flat_num);
        obj_traj(reg_ramp_num+flat_num+1:end) = acq_traj(ramp_num+flat_num)+(1:reg_ramp_num)*deltak;

%         % method: perfectly uniform interpolation,a straight line
%         Krange = acq_traj(end) - acq_traj(1);
%         deltaK2 = Krange / (reg_num-1);
%         obj_traj(1:end) = acq_traj(1):deltaK2:acq_traj(end); 

    else  
        % method: perfectly uniform interpolation,a straight line
        Krange = acq_traj(end) - acq_traj(1);                   % K空间总范围
        deltaK2 = Krange / (reg_num-1);                         % 均匀步长
        obj_traj(1:end) = acq_traj(1):deltaK2:acq_traj(end);    % 线性插值
    end
    if isplot~=0
        figure;plot(acq_traj,'.-');title('k value before and after regridding(/m)');
        x = ((acq_num-reg_num)/2+1:(acq_num-reg_num)/2+reg_num);    %表示需要从原始轨迹的左右两侧各截断的点数，以保持平台区居中
        hold on;plot(x,obj_traj,'o-');
    end
    if Regrid_Ramp == 0
        obj_traj = acq_traj;
        if isplot~=0
            figure;plot(acq_traj,'.-');title('undo regrid,k value(/m)');
            hold on;plot(obj_traj,'o-');
        end
    end
end


toc

%% find the dimension of data matrix
%========  initial definition ============
% noise
lMaxSamples_Noi = 0;        lMaxNoiseScanIndex = 0;
% navigator
lMaxSamples_Navi = 0;       lMaxNavigatorIndex = 0;                 
% pparef
lMaxSamples_PPA_REF = 0;                                lMaxPELine_PPA_REF = 0;     lMaxSlcNo_PPA_REF = 0;      lMaxRefIdx_PPA_REF = 0;
% pparef_nav 
                                                                                                                lMaxRefIdx_PPA_PEOFF = 0; 
% mbref_nav ks_data_peoff
                                                                                    lMaxSlcNo_IMG_PEOFF = 0;    lMaxRefIdx_IMG_PEOFF = 0;
% mbref
                                                                                    lMaxSlcNo_SLICE_REF = 0;    lMaxRefIdx_SLICE_REF = 0;  
% IMG ks_data(Here,we use a strategy: cell to store different b values)            
cyan_num_b = check_b_number(nacq, acq);

lMaxSamples_IMG = 0;        lMaxChaNo = 0;              lMaxPELine_IMG = 0;         lMaxSlcNo = 0;              lMaxAverageNo = zeros(1,cyan_num_b);  
lMaxContrast = zeros(1,cyan_num_b); lMaxRepeat = zeros(1,cyan_num_b);   lMaxBvalNo = 0;             lMaxBdirNo = zeros(1,cyan_num_b);                                                                                                              
%mshppa_ref
lMaxSamples_MSHPPA = 0;                                 lMaxPELine_MSHPPA = 0;                                  lMaxRefIdx_MSHPPA = 0;
%mshpc_data
                                                                                    lMaxSlcNo_MSHPCDATA = 0;    lMaxRefIdx_MSHPCDATA = 0;

%======== find the max size of data matrix =======
for acqno=1:nacq
%     [ACQMask,flaglist] = ACQFlag(acq.head.flags(acqno));
    iSamples        = acq.head.number_of_samples(acqno);
    iChannels       = acq.head.active_channels(acqno);       % channels
    lCurrPELine     = acq.head.idx.kspace_encode_step_1(acqno)+1;        
    lCurrSlcNo      = acq.head.idx.slice(acqno)+1;  
    lCurrRefIdx     = acq.head.idx.user(5,acqno)+1;

    lCurrBvalNo     = acq.head.idx.user(1,acqno)+1;
    
    lCurrAverageNo  = acq.head.idx.user(2,acqno)+1;
    lCurrContrast   = acq.head.idx.contrast(acqno) + 1;
    lCurrRepeat     = acq.head.idx.repetition(acqno)+1;
    lCurrBdirNo     = acq.head.idx.user(3,acqno)+1; 
        
    if      acq.head.flagIsSet('ACQ_IS_NOISE_MEASUREMENT',acqno) && ~acq.head.flagIsSet('ACQ_IS_RTFEEDBACK_DATA',acqno)
        % noise
        lMaxSamples_Noi = max(lMaxSamples_Noi,iSamples);
        lMaxNoiseScanIndex = lMaxNoiseScanIndex + 1;

    elseif  acq.head.flagIsSet('ACQ_IS_NAVIGATION_DATA',acqno)
        % navigator
        lMaxNavigatorIndex = lMaxNavigatorIndex + 1;   
        lMaxSamples_Navi = iSamples;

    elseif  acq.head.flagIsSet('ACQ_IS_PARALLEL_CALIBRATION',acqno) && ~acq.head.flagIsSet('DHL_EPI_PHASE_CORRECTION_PEOFF',acqno)
        % pparef
        lMaxSamples_PPA_REF = iSamples;
        lMaxPELine_PPA_REF = max(lMaxPELine_PPA_REF,lCurrPELine);
        lMaxSlcNo_PPA_REF = max(lMaxSlcNo_PPA_REF,lCurrSlcNo);
        lMaxRefIdx_PPA_REF = max(lMaxRefIdx_PPA_REF,lCurrRefIdx); 

    elseif  acq.head.flagIsSet('ACQ_IS_PARALLEL_CALIBRATION',acqno) && acq.head.flagIsSet('DHL_EPI_PHASE_CORRECTION_PEOFF',acqno)
        % pparef_nav
        lMaxRefIdx_PPA_PEOFF = max(lMaxRefIdx_PPA_PEOFF,lCurrRefIdx);

    elseif  ~acq.head.flagIsSet('ACQ_IS_PARALLEL_CALIBRATION',acqno) && acq.head.flagIsSet('DHL_EPI_PHASE_CORRECTION_PEOFF',acqno)
        % mbref_nav ks_data_peoff
        lMaxSlcNo_IMG_PEOFF = max(lMaxSlcNo_IMG_PEOFF,lCurrSlcNo);
        lMaxRefIdx_IMG_PEOFF = max(lMaxRefIdx_IMG_PEOFF,lCurrRefIdx);

    elseif  acq.head.flagIsSet('DHL_EPI_SLICE_REF',acqno) && ~acq.head.flagIsSet('ACQ_IS_PHASECORR_DATA',acqno)
        % mbref
        lMaxSlcNo_SLICE_REF = max(lMaxSlcNo_SLICE_REF,lCurrSlcNo);
        lMaxRefIdx_SLICE_REF = max(lMaxRefIdx_SLICE_REF,lCurrRefIdx);

    elseif  acq.head.flagIsSet('DHL_EPI_IMG_DATA',acqno)
        % IMG ks_data
        lMaxSamples_IMG = max(lMaxSamples_IMG,iSamples);      % samples
%         lMaxPELine_IMG = max(lMaxPELine_IMG,lCurrPELine);     % phase encoding
        lMaxSlcNo = max(lMaxSlcNo,lCurrSlcNo);                % slices
        lMaxBvalNo = max(lMaxBvalNo,lCurrBvalNo);
        lMaxAverageNo(lMaxBvalNo) = max(lMaxAverageNo(lMaxBvalNo),lCurrAverageNo);    % averages  
        lMaxContrast(lMaxBvalNo) = max(lMaxContrast(lMaxBvalNo), lCurrContrast);      % contrast (multi-echo)
        lMaxRepeat(lMaxBvalNo) =  max(lMaxRepeat(lMaxBvalNo), lCurrRepeat);           % repeats
        lMaxBdirNo(lMaxBvalNo) = max(lMaxBdirNo(lMaxBvalNo),lCurrBdirNo);
        if  acq.head.flagIsSet('ACQ_LAST_IN_SLICE',acqno)  
            lMaxsegment = acq.head.idx.segment(acqno)+1;
        end

    elseif  acq.head.flagIsSet('DHL_EPI_MSHPPA',acqno)
        % mshppa_ref
        lMaxSamples_MSHPPA = max(lMaxSamples_MSHPPA,iSamples);      % samples
        lMaxPELine_MSHPPA = max(lMaxPELine_MSHPPA,lCurrPELine);     % phase encoding
        lMaxRefIdx_MSHPPA = max(lMaxRefIdx_MSHPPA,lCurrRefIdx);

    elseif  acq.head.flagIsSet('DHL_EPI_IMG_PCDATA',acqno)
        % mshpc_data
        lMaxSlcNo_MSHPCDATA = max(lMaxSlcNo_MSHPCDATA,lCurrSlcNo);
        lMaxRefIdx_MSHPCDATA = max(lMaxRefIdx_MSHPCDATA,lCurrRefIdx);
    end

    lMaxChaNo = max(lMaxChaNo,iChannels);     % channels       
end
% PEline
lMaxPELine_IMG = MRD_header.encoding.encodingLimits.kspace_encoding_step_1.center*2;

% keep the necessary information
lMaxAverageNo = lMaxAverageNo(1:lMaxBvalNo);
lMaxContrast  = lMaxContrast(1:lMaxBvalNo);
lMaxRepeat    = lMaxRepeat(1:lMaxBvalNo);
lMaxBdirNo    = lMaxBdirNo(1:lMaxBvalNo);

%======== define data matrix ==========
ks_data = cell(1,lMaxBvalNo);
if is_regridding && Regrid_Ramp
    for j=1:lMaxBvalNo
        ks_data{j} = zeros(reg_num,lMaxChaNo,lMaxPELine_IMG,lMaxSlcNo,lMaxAverageNo(j),lMaxContrast(j),lMaxRepeat(j),lMaxBdirNo(j),'single');    %add lMaxContrast,lMaxRepeat -240415by haohao
    end
    ks_data_rpflag = zeros(lMaxPELine_IMG,1,'single');

    ks_data_peoff = zeros(reg_num,lMaxChaNo,lMaxPELine_IMG,lMaxSlcNo_IMG_PEOFF,'single');
    ks_data_peoff_rpflag = zeros(lMaxPELine_IMG,lMaxRefIdx_IMG_PEOFF,'single');

    slice_ref = zeros(reg_num,lMaxChaNo,lMaxPELine_IMG,lMaxSlcNo_SLICE_REF,lMaxRefIdx_SLICE_REF,'single');
    slice_ref_rpflag = zeros(lMaxPELine_IMG,lMaxRefIdx_SLICE_REF,'single');

    mshpc_data = zeros(reg_num,lMaxChaNo,lMaxPELine_IMG,lMaxSlcNo_MSHPCDATA,'single');
    mshpc_data_rpflag = zeros(lMaxPELine_IMG,lMaxRefIdx_MSHPCDATA,'single');
else
    for j=1:lMaxBvalNo
        ks_data{j} = zeros(lMaxSamples_IMG,lMaxChaNo,lMaxPELine_IMG,lMaxSlcNo,lMaxAverageNo(j),lMaxContrast(j),lMaxRepeat(j),lMaxBdirNo(j),'single');    %add lMaxContrast,lMaxRepeat -240415by haohao
    end
    ks_data_rpflag = zeros(lMaxPELine_IMG,1,'single');

    ks_data_peoff = zeros(lMaxSamples_IMG,lMaxChaNo,lMaxPELine_IMG,lMaxSlcNo_IMG_PEOFF,'single');
    ks_data_peoff_rpflag = zeros(lMaxPELine_IMG,lMaxRefIdx_IMG_PEOFF,'single');

    slice_ref = zeros(lMaxSamples_IMG,lMaxChaNo,lMaxPELine_IMG,lMaxSlcNo_SLICE_REF,lMaxRefIdx_SLICE_REF,'single');
    slice_ref_rpflag = zeros(lMaxPELine_IMG,lMaxRefIdx_SLICE_REF,'single');

    mshpc_data = zeros(lMaxSamples_IMG,lMaxChaNo,lMaxPELine_IMG,lMaxSlcNo_MSHPCDATA,'single');
    mshpc_data_rpflag = zeros(lMaxPELine_IMG,lMaxRefIdx_MSHPCDATA,'single');
end

ppa_ref = zeros(lMaxSamples_PPA_REF,lMaxChaNo,lMaxPELine_PPA_REF,lMaxSlcNo_PPA_REF,lMaxRefIdx_PPA_REF,'single');
ppa_ref_rpflag = zeros(lMaxPELine_PPA_REF,lMaxRefIdx_PPA_REF,'single');

ppa_ref_peoff = zeros(lMaxSamples_PPA_REF,lMaxChaNo,lMaxPELine_PPA_REF,lMaxSlcNo_PPA_REF,lMaxRefIdx_PPA_PEOFF,'single');
ppa_ref_peoff_rpflag = zeros(lMaxPELine_PPA_REF,lMaxRefIdx_PPA_PEOFF,'single');

navigator = zeros(lMaxSamples_Navi,lMaxChaNo,lMaxNavigatorIndex,'single');
noise = zeros(lMaxSamples_Noi,lMaxChaNo,lMaxNoiseScanIndex,'single');

mshppa_ref = zeros(lMaxSamples_MSHPPA,lMaxChaNo,lMaxPELine_MSHPPA,lMaxSlcNo,'single');
mshppa_ref_rpflag = zeros(lMaxPELine_MSHPPA,lMaxRefIdx_MSHPPA,'single');

toc
%% read data
tic
% prepare the necessary parameters for noise and navigator 
lCurrNoiseScanIndex = 0;
lCurrNavigatorIndex = 0;
% define RO according to whether or not to regrid
if (exist('obj_traj','var'))
    RO_num = size(obj_traj,2);
else
    RO_num = MRD_header.encoding.encodedSpace.matrixSize.x;
end

t0 = tic;
lastPct = -1;

for acqno=1:nacq
    % --- your work ---
    pct = floor(100*acqno/nacq);
    if pct ~= lastPct && (mod(pct,1)==0)  % 1%
        fprintf('\rProgress: %3d%% | %d/%d | elapsed %.1fs', pct, acqno, nacq, toc(t0));
        lastPct = pct;
    end

%     [ACQMask,flaglist] = ACQFlag(acq.head.flags(acqno));
    iSamples        = acq.head.number_of_samples(acqno);
    iChannels       = acq.head.active_channels(acqno);       % channels
    lCurrPELine     = acq.head.idx.kspace_encode_step_1(acqno)+1;        
    lCurrSlcNo      = acq.head.idx.slice(acqno)+1;  
    lCurrRefIdx     = acq.head.idx.user(5,acqno)+1;

    lCurrBvalNo     = acq.head.idx.user(1,acqno)+1;
    
    lCurrAverageNo  = acq.head.idx.user(2,acqno)+1;
    lCurrContrast   = acq.head.idx.contrast(acqno) + 1;
    lCurrRepeat     = acq.head.idx.repetition(acqno)+1;
    lCurrBdirNo     = acq.head.idx.user(3,acqno)+1;

    MatrixData = acq.data{acqno};
    if      acq.head.flagIsSet('ACQ_IS_REVERSE',acqno)
        MatrixData(1:1:end,:) = MatrixData(end:-1:1,:);
    end
    


    if      acq.head.flagIsSet('ACQ_IS_NOISE_MEASUREMENT',acqno) && ~acq.head.flagIsSet('ACQ_IS_RTFEEDBACK_DATA',acqno)
        % noise
        lCurrNoiseScanIndex = lCurrNoiseScanIndex+1;
        noise(:,:,lCurrNoiseScanIndex) = MatrixData;

    elseif  acq.head.flagIsSet('ACQ_IS_NAVIGATION_DATA',acqno)
        % navigator
        lCurrNavigatorIndex = lCurrNavigatorIndex + 1;
        navigator(:,:,lCurrNavigatorIndex) = MatrixData;

    elseif  acq.head.flagIsSet('ACQ_IS_PARALLEL_CALIBRATION',acqno) && ~acq.head.flagIsSet('DHL_EPI_PHASE_CORRECTION_PEOFF',acqno)
        % pparef
        ppa_ref(:,:,lCurrPELine,lCurrSlcNo,lCurrRefIdx) = MatrixData;
        %pparef_rpflag
        if      acq.head.flagIsSet('ACQ_IS_REVERSE',acqno)
            ppa_ref_rpflag(lCurrPELine,lCurrRefIdx) = -1;
        else
            ppa_ref_rpflag(lCurrPELine,lCurrRefIdx) = 1;
        end

    elseif  acq.head.flagIsSet('ACQ_IS_PARALLEL_CALIBRATION',acqno) && acq.head.flagIsSet('DHL_EPI_PHASE_CORRECTION_PEOFF',acqno)
        % pparef_nav
        ppa_ref_peoff(:,:,lCurrPELine,lCurrSlcNo,lCurrRefIdx) = MatrixData;
        %pparef_nav_rpflag
        if      acq.head.flagIsSet('ACQ_IS_REVERSE',acqno)
            ppa_ref_peoff_rpflag(lCurrPELine,lCurrRefIdx) = -1;
        else
            ppa_ref_peoff_rpflag(lCurrPELine,lCurrRefIdx) = 1;
        end

    elseif  ~acq.head.flagIsSet('ACQ_IS_PARALLEL_CALIBRATION',acqno) && acq.head.flagIsSet('DHL_EPI_PHASE_CORRECTION_PEOFF',acqno)
        % mbref_nav ks_data_peoff
        MatrixData2 = zeros(RO_num,iChannels);
        if is_regridding
            for i=1:iChannels
                MatrixData2(:,i) = interp1(acq_traj,MatrixData(:,i),obj_traj,'spline');
            end
        else
            MatrixData2 = MatrixData;
        end
        ks_data_peoff(:,:,lCurrPELine,lCurrSlcNo) = MatrixData2;
        % mbref_nav_rpflag  % ks_data_peoff_rpflag
        if      acq.head.flagIsSet('ACQ_IS_REVERSE',acqno)
            ks_data_peoff_rpflag(lCurrPELine,lCurrRefIdx) =  -1;
        else
            ks_data_peoff_rpflag(lCurrPELine,lCurrRefIdx) =  1;
        end

    elseif  acq.head.flagIsSet('DHL_EPI_SLICE_REF',acqno) && ~acq.head.flagIsSet('ACQ_IS_PHASECORR_DATA',acqno)
        % mbref
        MatrixData2 = zeros(RO_num,iChannels);
        if is_regridding
            for i=1:iChannels
                MatrixData2(:,i) = interp1(acq_traj,MatrixData(:,i),obj_traj,'spline');
            end
        else
            MatrixData2 = MatrixData;
        end
        slice_ref(:,:,lCurrPELine,lCurrSlcNo,lCurrRefIdx) = MatrixData2;
        % mbref_rpflag
        if      acq.head.flagIsSet('ACQ_IS_REVERSE',acqno)
            slice_ref_rpflag(lCurrPELine,lCurrRefIdx) = -1;
        else
            slice_ref_rpflag(lCurrPELine,lCurrRefIdx) = 1;
        end

    elseif  acq.head.flagIsSet('DHL_EPI_IMG_DATA',acqno)
        % IMG ks_data
        MatrixData2 = zeros(RO_num,iChannels);
        if is_regridding
            for i=1:iChannels
                MatrixData2(:,i) = interp1(acq_traj,MatrixData(:,i),obj_traj,'spline');
            end
        else
            MatrixData2 = MatrixData;
        end
        ks_data{lCurrBvalNo}(:,:,lCurrPELine,lCurrSlcNo,lCurrAverageNo,lCurrContrast,lCurrRepeat,lCurrBdirNo) = MatrixData2;
        % ks_data_rpflag
        if      acq.head.flagIsSet('ACQ_IS_REVERSE',acqno)
            ks_data_rpflag(lCurrPELine) = -1;
        else
            ks_data_rpflag(lCurrPELine) = 1;
        end

    elseif  acq.head.flagIsSet('DHL_EPI_MSHPPA',acqno)
        % mshppa_ref
        mshppa_ref(:,:,lCurrPELine,lCurrSlcNo) = MatrixData;
        %mshppa_ref_rpflag
        if      acq.head.flagIsSet('ACQ_IS_REVERSE',acqno)
            mshppa_ref_rpflag(lCurrPELine,lCurrRefIdx) = -1;
        else
            mshppa_ref_rpflag(lCurrPELine,lCurrRefIdx) = 1;
        end

    elseif  acq.head.flagIsSet('DHL_EPI_IMG_PCDATA',acqno)
        % mshpc_data
        MatrixData2 = zeros(RO_num,iChannels);
        if is_regridding
            for i=1:iChannels
                MatrixData2(:,i) = interp1(acq_traj,MatrixData(:,i),obj_traj,'spline');
            end
        else
            MatrixData2 = MatrixData;
        end
        mshpc_data(:,:,lCurrPELine,lCurrSlcNo) = MatrixData2; 
        % mshpc_data_rpflag
        if      acq.head.flagIsSet('ACQ_IS_REVERSE',acqno)
            mshpc_data_rpflag(lCurrPELine,lCurrRefIdx) = -1;
        else
            mshpc_data_rpflag(lCurrPELine,lCurrRefIdx) = 1;
        end
    end
    

end
toc
%% 利用rpflag，只保留ppa相关矩阵的非零行
% ppa_ref and ppa_ref_rpflag
if(numel(ppa_ref))
    PE_nonzero = find(ppa_ref_rpflag(:,1));
    ppa_ref = ppa_ref(:,:,PE_nonzero(1):PE_nonzero(end),:,:);
    ppa_ref_rpflag = ppa_ref_rpflag(PE_nonzero(1):PE_nonzero(end),:);
end

% ppa_ref_peoff and ppa_ref_peoff_rpflag
if(numel(ppa_ref_peoff))
PE_nonzero = find(ppa_ref_peoff_rpflag(:,1));
ppa_ref_peoff = ppa_ref_peoff(:,:,PE_nonzero(1):PE_nonzero(end),:);
ppa_ref_peoff_rpflag = ppa_ref_peoff_rpflag(PE_nonzero(1):PE_nonzero(end),:);
end

% calc sampling mask
ks_mask = abs(ks_data{1}(:,1,:,1,1,1,1,1)); 
ks_mask(ks_mask > 0) = 1;
ks_mask = squeeze(ks_mask);

% % show the main data: ks_data
% disp('******  Number of Rawdata_Bvalue:  *******' );
% disp(['*       Number of Bvalue:       ' num2str(lMaxBvalNo) '        *']);
% disp('******************************************');
% disp('           ');
% for j=1:size(ks_data,2)
%     sizeks_data = [size(ks_data{j}),ones(1,8-size(size(ks_data{j}),2))];
%     disp(['******** Rawdata_' num2str(j) 'th_Bvalue Size: ********']);
%     disp(['*Samples:                ' num2str(sizeks_data(1))]);
%     disp(['*UsedChannels:           ' num2str(sizeks_data(2))]);
%     disp(['*PELine:                 ' num2str(sizeks_data(3))]);
%     disp(['*Slice:                  ' num2str(sizeks_data(4))]);
%     disp(['*Average:                ' num2str(sizeks_data(5))]);
%     disp(['*Contrast:               ' num2str(sizeks_data(6))]);
%     disp(['*Repeat:                 ' num2str(sizeks_data(7))]);
%     disp(['*number of Bdirection:   ' num2str(sizeks_data(8))]); 
%     disp('******************************************');
% end


%% finish and close h5 file
dset.close();
toc

%% show the dimensions of each data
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

%% save ks_data
% bval = ["b1000"];
% %bval = ["b0","b0","b0","b1000","b0"];
% nshot = 3;
% for ii = 1:size(ks_data,2)
%     
%     [RO,CH,PE,~,AverageNo,ContrastNo,RepeatNo,DirNo] = size(ks_data{1,ii});
%     % ½«Ç·²É²¿·Ö½ØÈ¥
%     iks_data = ifftc(ks_data{1,ii},1);
%     %arrShow(iks_data);
%     size(ks_data{1,ii})
%     rawdata = fftc(iks_data(RO/4+1:3*RO/4,:,:,:,:),1);% RO always double acqusition
%     if strcmp(bval(ii),'b0')
%         rawdata = permute(rawdata,[1,3,2,4]);   %ROk PE CH SLC
%         size(rawdata)
%     else
%         rawdata = permute(rawdata,[1,3,2,4,5]);   %ROk PE CH SLC DIR
%         size(rawdata)
%     end
%     k_rawdata{1,ii}=rawdata;
% end
% 
% % save slice_ref
% % save mbref:         slice_ref
% % arrShow(slice_ref,'mbref')
% [RO,CH,PE,SLC,FD] = size(slice_ref);
% ik_slice_ref = ifftc(slice_ref,1);
% mbref = fftc(ik_slice_ref(RO/4+1:3*RO/4,:,:,:,:),1);
% % mbref = permute(mbref,[1,3,2,4,5]);
% size(mbref)
% 
% 
% % save ks_data_peoff
% % save mbref_nav:     ks_data_peoff
% % arrShow(ks_data_peoff,'mbref_nav')
% [RO,CH,PE,SLC] = size(ks_data_peoff);
% iks_data_peoff = ifftc(ks_data_peoff,1);
% mbref_nav = fftc(iks_data_peoff(RO/4+1:3*RO/4,:,:,:),1);
% % mbref_nav = permute(mbref_nav,[1,3,2,4]);
% size(mbref_nav)
% 
% % save rawdata_nav:    mbref_nav
% % arrShow(mbref_nav(:,:,:,1:63)+mbref_nav(:,:,:,64:end),'rawdata_nav')
% AccZ =2;
% rawdata_nav = zeros(RO/2,CH,PE,SLC/AccZ);
% % rawdata_nav = permute(rawdata_nav,[1,3,2,4]);
% for ii = 1:AccZ
%     rawdata_nav = rawdata_nav+mbref_nav(:,:,:,1+(ii-1)*SLC/AccZ:ii*SLC/AccZ);
% end
% size(rawdata_nav)
% 
% % save ppa_ref
% % save pparef:        ppa_ref
% % arrShow(ppa_ref,'pparef')
% [RO,CH,PE,SLC,FD] = size(ppa_ref);
% ik_ppa_ref = ifftc(ppa_ref,1);
% pparef = fftc(ik_ppa_ref(RO/4+1:3*RO/4,:,:,:,:),1);
% % pparef = permute(pparef,[1,3,2,4,5]);
% size(pparef)
% 
% % save ppa_ref_peoff
% % save pparef_nav:    ppa_ref_peoff
% % arrShow(ppa_ref_peoff,'pparef_nav')
% [RO,CH,PE,SLC] = size(ppa_ref_peoff);
% ik_ppa_ref_peoff = ifftc(ppa_ref_peoff,1);
% pparef_nav = fftc(ik_ppa_ref_peoff(RO/4+1:3*RO/4,:,:,:),1);
% % pparef_nav = permute(pparef_nav,[1,3,2,4]);
% size(pparef_nav)
% 
% % save undersampleing position record
% % rawdata:ks_data_rpflag     rawdata_nav: ks_data_peoff_rpflag
% rawdata_rpflag = ks_data_rpflag;
% size(rawdata_rpflag)
% 
% rawdata_nav_rpflag = ks_data_peoff_rpflag;
% size(rawdata_nav_rpflag)
% 
% % mbref: slice_ref_rpflag    
% mbref_rpflag = slice_ref_rpflag;
% size(mbref_rpflag)
% 
% % pparef: ppa_ref_rpflag     pparef_nav: ppa_ref_peoff_rpflag
% [PE,FD] = size(ppa_ref_rpflag);
% PE_nonzero = find(ppa_ref_rpflag(:,1));
% pparef_rpflag = ppa_ref_rpflag(PE_nonzero(1):PE_nonzero(end),:);
% size(pparef_rpflag)
% 
% [PE,FD] = size(ppa_ref_peoff_rpflag);
% PE_nonzero = find(ppa_ref_peoff_rpflag);
% pparef_nav_rpflag = ppa_ref_peoff_rpflag(PE_nonzero(1):PE_nonzero(end),:);
% size(pparef_nav_rpflag)
% 
% save("/data/users/yzhou/Mulitishot/Data/20250720/ssh_mb2_6.mat","k_rawdata","mbref","mbref_nav","rawdata_nav","pparef","pparef_nav","rawdata_rpflag","rawdata_nav_rpflag","mbref_rpflag","pparef_rpflag","pparef_nav_rpflag","-v7.3")
%% save pulseq data 
bval = ["b1000"];
% bval = ["b0","b1000","b1000","b1000","b1000","b1000","b1000","b1000","b1000"];

for ii = 1:size(ks_data,2)
    
    [RO,CH,PE,~,AverageNo,ContrastNo,RepeatNo,DirNo] = size(ks_data{1,ii});
    % ½«Ç·²É²¿·Ö½ØÈ¥
    iks_data = ifftc(ks_data{1,ii},1);
    %arrShow(iks_data);
    size(ks_data{1,ii})
    rawdata = fftc(iks_data(RO/4+1:3*RO/4,:,:,:,:),1);% RO always double acqusition
    if strcmp(bval(ii),'b0')
        rawdata = permute(rawdata,[1,3,2,4]);   %ROk PE CH SLC
        size(rawdata)
    else
        rawdata = permute(rawdata,[1,3,2,4,5]);   %ROk PE CH SLC DIR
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




% save("/data/users/yzhou/Mulitishot/Data/20251016/epi_dti.mat","k_rawdata","mbref","mbref_nav","rawdata_nav","rawdata_rpflag","rawdata_nav_rpflag","mbref_rpflag","-v7.3")
%%
% save("mat_data/epi_dit.mat","k_rawdata","mbref","mbref_nav","rawdata_nav","rawdata_rpflag","rawdata_nav_rpflag","mbref_rpflag","-v7.3")

%% Connect to data

num_slc = 35;
p_13245 = [1,3,2,4,5];
mbref_permuted = permute(mbref, p_13245);
size(mbref_permuted)
mbref_slc = mbref_permuted(:,:,:,num_slc,1);
% save(fullfile(ps.ip, "mbref_slc.mat"), "mbref_slc")

[RO_pparef,~,~,~,~] = size(ppa_ref);
size(ppa_ref)
iks_pparef = ifftc(ppa_ref,1);
pparef_reshape = fftc(iks_pparef(RO_pparef/4+1:3*RO_pparef/4,:,:,:,:),1);
pparef_permuted = permute(pparef_reshape,p_13245);
size(pparef_permuted)
pparef_slc = pparef_permuted(:,:,:,num_slc,1);
% save(fullfile(ps.ip, "pparef_slc.mat"), "pparef_slc")

%%
for acqno=1:nacq
    lCurrBvalNo     = acq.head.idx.user(1,acqno)+1;
end