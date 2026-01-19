# %%
from bart import bart
import matplotlib.pyplot as plt
import os
import scipy.io as sio
from types import SimpleNamespace
import plot_utils
import utils

show_imgs = plot_utils.show_imgs


# %% ==========================================
ps = SimpleNamespace()
ps.bp = '/data/users/cyang/dtd_subspace/0119_ngc'
UIDnumber = '3_b0_2mmiso_AP'
ps.ip = os.path.join(ps.bp, 'DATA', 'brain', UIDnumber, 'MAT')  # <- actual input data
ps.op = os.path.join(ps.bp, 'processed', 'brain',  UIDnumber)  # <- store output here
ps.zp = os.path.join(ps.bp, 'tmp')  # <- store temporary files here

data_path = ps.ip 

if os.path.exists(data_path):
    print(os.listdir(data_path))
else:
    raise FileNotFoundError(f"Path {data_path} does not exist.")


mbref_slc = sio.loadmat(os.path.join(data_path, "k_mbref_ngc_slc.mat"))["mbref_slc"]
# with h5py.File(os.path.join(data_path, "mbref_slc.mat"), 'r') as f:
#     mbref_slc = f['mbref_slc'][:]
pparef_slc = sio.loadmat(os.path.join(data_path, "k_pparef_ngc_slc.mat"))["pparef_slc"]
print(mbref_slc.shape)
print(pparef_slc.shape)

# mbref_slc_trans = mbref_slc.transpose(1,2,0)
# print(mbref_slc_trans.shape)


img = bart(1, 'fft -u 3', mbref_slc)
print(img.shape)
fig, axes = plt.subplots(1,3)
axes[0].imshow(abs(img[:,:,0]), cmap='gray')
axes[1].imshow(abs(img[:,:,1]), cmap='gray')
axes[2].imshow(abs(img[:,:,2]), cmap='gray')


mbref_embed = utils.embed_center(pparef_slc, mbref_slc)
mbref_slc_bart = mbref_embed[:,:,None, :]
# show_imgs(abs((rec_SMSNLINV_full_mbref - rec_ESPIRiT_full_mbref)[None,...]), titles=["Difference"])

# %%
num_coils = 10
meas_cc = bart(1, f"cc -p{num_coils} -A -S", mbref_slc_bart)
utils.pipe(meas_cc)
# %%
cc_sens = bart(1, 'ecalib -m1', meas_cc) 
show_imgs(abs(cc_sens.squeeze().transpose(2,0,1)), cmap='jet')