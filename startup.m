%%
ps_matlab_tool = '/data/users/cyang/matlab_tools';
dir(ps_matlab_tool)
%%
ps_slice_grappa_code = fullfile(ps_matlab_tool, "Slice_grappa_code");
ps_ismrmrd = fullfile(ps_matlab_tool, "ismrmrd");
ps_ncigt_fil_v2 = fullfile(ps_matlab_tool, "ncigt_fil_v2/source_code/matlab/");

addpath(genpath(ps_slice_grappa_code))
addpath(genpath(ps_ismrmrd))
addpath(genpath(ps_ncigt_fil_v2))

run("/data/users/cyang/src/bart/startup.m")