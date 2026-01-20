# %%
from bart import bart
import matplotlib.pyplot as plt
import os
import scipy.io as sio
from types import SimpleNamespace
import plot_utils
import utils
import numpy as np
import nibabel as nib
import sigpy as sp 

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


# mbref_slc = sio.loadmat(os.path.join(data_path, "k_mbref_ngc_slc.mat"))["mbref_slc"]
# with h5py.File(os.path.join(data_path, "mbref_slc.mat"), 'r') as f:
#     mbref_slc = f['mbref_slc'][:]
# pparef_slc = sio.loadmat(os.path.join(data_path, "k_pparef_ngc_slc.mat"))["pparef_slc"]
mbref_pparef = sio.loadmat(os.path.join(data_path, "mbref_pparef_ngc.mat"))
mbref = mbref_pparef["k_mbref_ngc"]
pparef = mbref_pparef["pparef_reshape"]
print(mbref.shape)
print(pparef.shape)

mbref_slc = mbref[...,35]
pparef_slc = pparef[...,35]

print(mbref_slc.shape)  # Nx, Ny, Nc
print(pparef_slc.shape)

# mbref_slc_trans = mbref_slc.transpose(1,2,0)
# print(mbref_slc_trans.shape)


img = bart(1, 'fft -u 3', mbref_slc)
print(img.shape)
fig, axes = plt.subplots(1,3)
axes[0].imshow(abs(img[:,:,0]), cmap='gray')
axes[1].imshow(abs(img[:,:,1]), cmap='gray')
axes[2].imshow(abs(img[:,:,2]), cmap='gray')


mbref_embed = utils.embed_center(pparef_slc[:,:,None,:], mbref_slc[:,:,None,:])
mbref_slc_bart = mbref_embed
# show_imgs(abs((rec_SMSNLINV_full_mbref - rec_ESPIRiT_full_mbref)[None,...]), titles=["Difference"])

# %%
num_coils = 10
meas_cc = bart(1, f"cc -p{num_coils} -A -S", mbref_slc_bart)

utils.pipe(meas_cc)
# %%
cc_sens = bart(1, 'ecalib -m1', meas_cc) 
show_imgs(abs(cc_sens.squeeze().transpose(2,0,1)), cmap='jet')
# %% full kspace recon with cc_sens
mbref_bart = np.moveaxis(mbref, -2, -1)  # to (Nx, Ny, Nc, 1)
print(mbref_bart.shape)
pparef_bart = np.moveaxis(pparef, -2, -1)
print(pparef_bart.shape)

mbref_embed_full = utils.embed_center(pparef_bart, mbref_bart)

meas_cc_full = bart(1, f"cc -p{num_coils} -A -S", mbref_embed_full)
mbref_sens = bart(1, 'ecalib -m1', meas_cc_full)
print(f"meas_cc_full.shape: {meas_cc_full.shape}")
print(f"mbref_sens.shape: {mbref_sens.shape}")
# %%
level_debug = '-d 5'
rec_ESPIRiT_full_mbref = bart(1, f'pics {level_debug} -S -e -l2 -r0.01', meas_cc_full, mbref_sens)
print(f"rec_ESPIRiT_full_mbref.shape: {rec_ESPIRiT_full_mbref.shape}")
plot_utils.help_show_imgs(rec_ESPIRiT_full_mbref[...,30:46])
plt.imshow(np.abs(rec_ESPIRiT_full_mbref[...,35]), cmap='gray')
plt.colorbar()

dict_recon = {}

for slc in [30, 35, 40, 45]:
    mbref_slc_bart = mbref_embed_full[:,:,slc:slc+1, :]
    print(mbref_slc_bart.shape)
    meas_cc = bart(1, f"cc -p{num_coils} -A -S", mbref_slc_bart)
    dict_recon[slc] = utils.pipe(meas_cc)

# %% import dicom
nii = '/data/users/cyang/DICOM_YANGCHENG/NII'
dwi_nii = nib.load(os.path.join(nii, '_b0_2mmiso_AP_20260118122029_301.nii.gz'))
dwi_data = dwi_nii.get_fdata()
print(dwi_data.shape)

for slc in [30, 35, 40, 45]:
    fig, axes = plt.subplots(1,2, figsize=(15,6))
    brain0 = np.abs(dict_recon[slc][0])
    brain0 = np.rot90(brain0)
    brain0 = brain0 / np.max(brain0)
    im0 = axes[0].imshow(brain0, cmap='gray', vmin=0.05, vmax=0.95)
    axes[0].set_title(f"ESPIRiT slice {slc}")
    axes[0].axis('off')
    plt.colorbar(im0, ax=axes[0])

    brain1 = np.rot90(dwi_data[:,:,69 - slc], k = 3)
    brain1 = brain1 / np.max(brain1)
    im1 = axes[1].imshow(brain1, cmap='gray')
    axes[1].set_title(f"NII DWI b0 slice {slc}")
    axes[1].axis('off')
    plt.colorbar(im1, ax=axes[1])
    plt.savefig(os.path.join('../figs', f'Fig4a_slice{slc}.png'), dpi=300)
    plt.show()

# %% 
mbref_pparef = sio.loadmat(os.path.join(data_path, "mbref_pparef_ngc.mat"))
mbref = mbref_pparef["k_mbref_ngc"]
mbref = mbref.transpose(0,1,3,2)  # Nx, Ny, Nz, Nc
pparef = mbref_pparef["pparef_reshape"]
pparef = pparef.transpose(0,1,3,2)
print(f"mbref.shape: {mbref.shape}")
print(f"pparef.shape: {pparef.shape}")

mbref_slc = mbref[...,[34, 69], :]
pparef_slc = pparef[...,[34, 69], :]

print(f"mbref_slc.shape: {mbref_slc.shape}")  # Nx, Ny, Nc
print(f"pparef_slc.shape: {pparef_slc.shape}")
rss_mbref = sp.rss(sp.fft(mbref_slc), axes=-1)
print(f"rss_mbref.shape: {rss_mbref.shape}")
fig, axes = plt.subplots(1,2)
axes[0].imshow(rss_mbref[...,0], cmap='gray')
axes[1].imshow(rss_mbref[...,1], cmap='gray')
plt.show()

k_rawdata_ngc = sio.loadmat(os.path.join(data_path, "k_rawdata_ngc.mat"))["k_rawdata_ngc"]
k_rawdata_ngc = k_rawdata_ngc.transpose(0,1,3,2)  # Nx, Ny, Nz, Nc
print(f"k_rawdata_ngc.shape: {k_rawdata_ngc.shape}")

k_rawdata_ngc_slc = k_rawdata_ngc[...,34:35, :]
print(f"k_rawdata_ngc_slc.shape: {k_rawdata_ngc_slc.shape}")
fig, axes = plt.subplots(1,2)
axes[0].imshow(np.linalg.norm(sp.fft(k_rawdata_ngc_slc[...,0]), ord=2, axis=-1), cmap='gray')
axes[1].imshow(sp.rss(sp.fft(k_rawdata_ngc_slc), axes=-1), cmap='gray')
plt.show()


mbref_embed_sms = utils.embed_center(pparef_slc, mbref_slc)
print(f"mbref_embed_sms.shape: {mbref_embed_sms.shape}")
meas_cc_sms = bart(1, f"cc -p{num_coils} -A -S", mbref_embed_sms)
print(f"meas_cc_sms.shape: {meas_cc_sms.shape}")
b0_cc = bart(1, f"cc -p{num_coils} -A -S", k_rawdata_ngc_slc)
print(f"b0_cc.shape: {b0_cc.shape}")

mbref_sens = np.zeros_like(meas_cc_sms)
mbref_sens = mbref_sens.reshape((mbref_sens.shape[0], mbref_sens.shape[1], 1, mbref_sens.shape[3], mbref_sens.shape[2]))
print(f"mbref_sens.shape: {mbref_sens.shape}")
for i in range(meas_cc_sms.shape[2]):
    mbref_sens[:,:,:,:,i] = bart(1, 'ecalib -m1', meas_cc_sms[:,:,i:i+1,:])

debug = True

if debug: 
    level_debug = '-d 5'
pics_cmd = f'pics {level_debug} -S -e -l2 -r0.01'
pics_cmd = f'pics {level_debug} -i 100 -S -c -R L:3:3:0.00005 -R W:3:0:0.00001'

print(f"pics_cmd: {pics_cmd}")
print(f"k_rawdata_ngc_slc.shape: {b0_cc.shape}")
print(f"mbref_sens.shape: {mbref_sens.shape}")
## %%
rec_ESPIRiT_full_mbref = bart(1, pics_cmd, b0_cc, mbref_sens)
print(f"rec_ESPIRiT_full_mbref.shape: {rec_ESPIRiT_full_mbref.shape}")
plot_utils.help_show_imgs(rec_ESPIRiT_full_mbref.squeeze())
plot_utils.help_show_imgs(mbref_sens[...,0,:].squeeze())

# %%
