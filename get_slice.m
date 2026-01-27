function [slice, fn_slc] =  get_slice(path_input, path_output, fn_pref, idx_slc, debug_level)
if debug_level >= 1
    fprintf("input:%s\toutput:%s\tfn_pref:%s", path_input, path_output, fn_pref)
end

lte_ps = fullfile(path_input, [fn_pref, '.nii.gz']);

lte_read = niftiread(lte_ps);
if debug_level >= 1
    size(lte_read)
end
slice = lte_read(:,:,idx_slc,:);

lte_info = niftiinfo(lte_ps);
lte_info.ImageSize = size(slice);


lte_bval_ps = fullfile(path_input, [fn_pref, '.bval']);
lte_bval = readmatrix(lte_bval_ps, "FileType","text");
lte_bvec_ps = fullfile(path_input, [fn_pref, '.bvec']);
lte_bvec = readmatrix(lte_bvec_ps, "FileType","text");

fn_slc = [fn_pref, '_slc' ,num2str(idx_slc)];
if debug_level >= 1
    fprintf('output filename: %s\n', fn_slc)
end
output_filename_nii_gz = fullfile(path_output, [fn_slc '.nii.gz']);
if debug_level >= 1
    fprintf('nii gz name: %s\n', output_filename_nii_gz)
end
niftiwrite(slice, output_filename_nii_gz, lte_info);
writematrix(lte_bvec, fullfile(path_output, [fn_slc '.bvec']), 'FileType','text')
writematrix(lte_bval, fullfile(path_output, [fn_slc '.bval']), 'FileType','text')

end