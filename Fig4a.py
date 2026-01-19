# %%
from bart import bart
import matplotlib.pyplot as plt
import os
import scipy.io as sio
from types import SimpleNamespace
import plot_utils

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


def embed_center(acs, mbref):
    """
    acs: shape (RO_acs, PE_acs, COIL)  (complex)
    return: full kspace (RO_full, PE_full, COIL) with ACS centered
    """
    RO_acs, PE_acs, C = acs.shape
    RO_full, PE_full, Nc = mbref.shape
    assert C == Nc, "Number of coils in acs and mbref must match."
    out = mbref.copy() 

    ro0 = (RO_full - RO_acs)//2
    pe0 = (PE_full - PE_acs)//2
    out[ro0:ro0+RO_acs, pe0:pe0+PE_acs, :] = acs
    return out

mbref_embed = embed_center(pparef_slc, mbref_slc)

mbref_slc_bart = mbref_embed[:,:,None, :]
def pipe(mbref_slc_bart, debug=True):
    mbref_sens = bart(1, 'ecalib -m1', mbref_slc_bart)
    if debug:
        print(mbref_sens.shape)
        show_imgs(abs(mbref_sens.squeeze().transpose(2,0,1)))
    #   , ncols=4, titles=[f"Coil {i}" for i in range(mbref_sens.shape[3])])

    rec_ESPIRiT_full_mbref = bart(1, 'pics -S -e -l2 -r0.01', mbref_slc_bart, mbref_sens)
    if debug:
        print(rec_ESPIRiT_full_mbref.shape)
        # show_imgs(abs(rec_ESPIRiT_full_mbref[None,...]))
        plt.imshow(abs(rec_ESPIRiT_full_mbref), cmap='gray')
        plt.colorbar()


    rec_SMSNLINV_full_mbref = bart(1, "nlinv -S -i 9", mbref_slc_bart)
    if debug:
        print(rec_SMSNLINV_full_mbref.shape)
        # show_imgs(abs(rec_SMSNLINV_full_mbref[None, ...]))
        plt.imshow(abs(rec_SMSNLINV_full_mbref), cmap='gray')
        plt.colorbar()

# show_imgs(abs((rec_SMSNLINV_full_mbref - rec_ESPIRiT_full_mbref)[None,...]), titles=["Difference"])

# %%
num_coils = 10
meas_cc = bart(1, f"cc -p{num_coils} -A -S", mbref_slc_bart)
pipe(meas_cc)
# %%
cc_sens = bart(1, 'ecalib -m1', meas_cc) 
show_imgs(abs(cc_sens.squeeze().transpose(2,0,1)), cmap='jet')