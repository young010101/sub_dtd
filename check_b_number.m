function lMaxBvalNo = check_b_number(nacq, acq)
% Find number of b values.
% 
% Syntax
% Inputs
%   nacq  - Number of acquisitions
lMaxBvalNo = 0;
for acqno=1:nacq
    lCurrBvalNo     = acq.head.idx.user(1,acqno)+1;
    lMaxBvalNo = max(lMaxBvalNo,lCurrBvalNo);
end

disp(lMaxBvalNo)
end