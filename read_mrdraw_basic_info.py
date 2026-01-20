# %%
from concurrent.futures import ThreadPoolExecutor, as_completed
import multiprocessing
from cyanutils import timeer
import scipy.io as sio
import torch
import logging
from collections import defaultdict
from enum import Enum
import os
import numpy as np
import ismrmrd
from tqdm import tqdm
from scipy.interpolate import interp1d
import matplotlib.pyplot as plt

from skimage.util import montage
from skimage.metrics import structural_similarity as ssim
from skimage.metrics import peak_signal_noise_ratio as psnr

# ==================== 配置参数 ====================
Regrid_Ramp = True  # 是否进行 ramp-sampling regridding
isplot = False  # 是否画轨迹图
save_info_to_path = False

file_path = "/data/users/cyang/20251212_195625_YANG CHENG_227/13_b0_1.4mmiso_PA/UID_7582925538894129833_b0_1.4mmiso_PA.h5"
file_dir = "/data/users/cyang/20251212_195625_YANG CHENG_227/8_LTE_2mmiso_PA/"
file_name = "UID_7582925538894128208_LTE_2mmiso_PA.h5"
file_path = file_dir + file_name

if not os.path.exists(file_path):
    raise ValueError("File does not exist!")

# %% =================== 过采样裁剪与保存 ===================
def fftc(x: np.ndarray | torch.Tensor) -> np.ndarray | torch.Tensor:
    if isinstance(x, np.ndarray):
        return np.fft.fftshift(np.fft.fft(np.fft.fftshift(x, axis=0), axis=0), axis=0)
    if isinstance(x, torch.Tensor):
        return torch.fft.fftshift(torch.fft.fft(torch.fft.fftshift(x, dim=0), dim=0), dim=0)
    raise ValueError("Input must be np.ndarray or torch.Tensor")


def ifftc(x: np.ndarray | torch.Tensor) -> np.ndarray | torch.Tensor:
    if isinstance(x, np.ndarray):
        return np.fft.ifftshift(np.fft.ifft(np.fft.ifftshift(x, axis=0), axis=0), axis=0)
    if isinstance(x, torch.Tensor):
        return torch.fft.ifftshift(torch.fft.ifft(torch.fft.ifftshift(x, dim=0), dim=0), dim=0)
    raise ValueError("Input must be np.ndarray or torch.Tensor")


def ifft2c(x: np.ndarray | torch.Tensor, dim=(0,1)) -> np.ndarray | torch.Tensor:
    if isinstance(x, np.ndarray):
        return np.fft.ifftshift(np.fft.ifft2(np.fft.ifftshift(x, axes=dim), axes=dim), axes=dim)
    if isinstance(x, torch.Tensor):
        return torch.fft.ifftshift(torch.fft.ifft2(torch.fft.ifftshift(x, dim=dim), dim=dim), dim=dim)
    raise ValueError("Input must be np.ndarray or torch.Tensor")


def fft_show(slice, ax=None):
    print(slice.shape) 
    # img = bart(1, 'fft -i -u 3', slice)
    img = ifft2c(slice) 
    if ax is None:
        plt.imshow(abs(img))
    else:
        ax.imshow(abs(img))

def plt_imshow_abs(data, title="", ax=None):
    if ax is None:
        ax = plt.gca()
    ax.imshow(abs(data))
    if title:
        ax.set_title(title)
# %% 打开数据集
dset = ismrmrd.Dataset(file_path, create_if_needed=False)
header = ismrmrd.xsd.CreateFromDocument(dset.read_xml_header())

# 判断是否为 ConventionalEPI（决定是否需要 regridding）
if (
    hasattr(header.encoding[0], "trajectoryDescription")
    and header.encoding[0].trajectoryDescription.identifier == "ConventionalEPI"
):
    is_regridding = True
    print("trajectoryDescription: ConventionalEPI")
else:
    is_regridding = False

# %% ==================== 打印header ====================
for key, val in vars(header).items():
    print(f"{key}:")
    if val is None:
        print(f"  {val}")
    elif isinstance(val, (str, int, float)):
        print(f"  Value: {val}:")
    elif isinstance(val, list):
        print(f"  Length: {len(val)}")
        for i, item in enumerate(val):
            print(f"  [{i}]:")
            if hasattr(item, "__dict__"):
                for sub_key, sub_val in vars(item).items():
                    print(f"    {sub_key}:")
                    if sub_val is None:
                        continue
                    if hasattr(sub_val, "__dict__"):
                        for sub_sub_key, sub_sub_val in vars(sub_val).items():
                            print(f"      {sub_sub_key}: {sub_sub_val}")
                    else:
                        raise ValueError("Unknown sub-attribute type!")
    elif hasattr(val, "__dict__"):
        for sub_key, sub_val in vars(val).items():
            print(f"  {sub_key}: {sub_val}")
    else:
        raise ValueError("Unknown attribute type!")

# # %%
# def print_isismrmrd_header(header, indent=0):
#     indent_str = "  " * indent

#     for attr_name in vars(header):
#         attr_value = getattr(header, attr_name)

#         if attr_value is None:
#             print(f"{indent_str}{attr_name}: None")
#         elif isinstance(attr_value, (str, int, float)):
#             print(f"{indent_str}{attr_name}: {attr_value}")
#         elif isinstance(attr_value, list):
#             print(f"{indent_str}{attr_name}: [")
#             for i, item in enumerate(attr_value):
#                 print(f"{indent_str}  [{i}]:")
#                 print_isismrmrd_header(item, indent + 2)
#             print(f"{indent_str}]")
#         elif hasattr(attr_value, '__dict__'):
#             print(f"{indent_str}{attr_name}: {type(attr_value).__name__}")
#             for sub_attr in vars(attr_value):
#                 sub_value = getattr(attr_value, sub_attr)
#                 if sub_value is None:
#                     print(f"{indent_str}  {sub_attr}: None")
#                 elif isinstance(sub_value, (str, int, float)):
#                     print(f"{indent_str}  {sub_attr}: {sub_value}")
#                 elif hasattr(sub_value, '__dict__'):
#                     print(f"{indent_str}  {sub_attr}:")
#                     print_isismrmrd_header(sub_value, indent + 2)
#                 else:
#                     print(f"{indent_str}  {sub_attr}: {sub_value}")

# print_isismrmrd_header(header)

# %%==================== Ramp-sampling regridding 准备 ====================
if is_regridding:
    print("Performing ramp-sampling regridding...")
    print("Extracting trajectory information from header...")
    traj_desc = header.encoding[0].trajectoryDescription

    # 提取 userParameterLong
    user_long = {p.name: p.value for p in traj_desc.userParameterLong}

    print("=============UserParameterLong================")
    for p in traj_desc.userParameterLong:
        print(f"{p.name}: {p.value}")

    rampUpTime = user_long.get("rampUpTime", 0)  # us
    RegridNumber = user_long.get("RegridNumber", 0)

    # 提取 userParameterDouble
    user_double = {p.name: p.value for p in traj_desc.userParameterDouble}

    print("=============UserParameterDouble================")
    for p in traj_desc.userParameterDouble:
        print(f"{p.name}: {p.value}")

    AdcStartTime_us = user_double.get("AdcStartTime_us", 0)  # us
    dwellTime = user_double.get("dwellTime", 0)  # us

    # 找到最后一个有轨迹的 acquisition（通常在倒数第二或更早）
    acq_traj = None
    # for acq in reversed(dset.acquisitions()):
    nacq = dset.number_of_acquisitions()
    for tr in range(nacq - 1, 0, -1):
        acq = dset.read_acquisition(tr)
        if acq.traj is not None and acq.traj.size > 0:
            acq_traj = np.array(acq.traj).squeeze()  # shape: (samples,)
            break

    if acq_traj is None:
        raise ValueError("No trajectory found in the dataset!")
    print(f"acq_traj shape: {acq_traj.shape}")

    acq_num = len(acq_traj)
    reg_num = RegridNumber

    # 生成目标均匀轨迹 obj_traj
    if reg_num < acq_num:
        # 计算 ramp 和 flat 区域点数
        ramp_num = int(np.round((rampUpTime - AdcStartTime_us) / dwellTime))
        flat_num = acq_num - 2 * ramp_num
        reg_ramp_num = (reg_num - flat_num) // 2
        deltak = acq_traj[acq_num // 2] - acq_traj[acq_num // 2 - 1]

        obj_traj = np.zeros(reg_num, dtype=np.single)
        obj_traj[:reg_ramp_num] = (
            acq_traj[ramp_num] + np.arange(-reg_ramp_num, 0) * deltak
        )
        obj_traj[reg_ramp_num : reg_ramp_num + flat_num] = acq_traj[
            ramp_num : ramp_num + flat_num
        ]
        obj_traj[reg_ramp_num + flat_num :] = (
            acq_traj[ramp_num + flat_num] + np.arange(1, reg_ramp_num + 1) * deltak
        )

        print("=============Regridding Parameters (calculated)================")
        print(f"Ramp samples (single): {ramp_num}, Flat samples: {flat_num}")
        print(f"Regrid ramp samples: {reg_ramp_num}, Regrid total samples: {reg_num}")
        print(f"deltak: {deltak}")
        print(f"acq_traj shape: {acq_traj.shape}")
        print(f"obj_traj shape: {obj_traj.shape}")
    else:
        raise ValueError(
            "RegridNumber should be less than the number of acquired samples!"
        )

    if isplot:
        plt.figure()
        plt.plot(acq_traj, ".-", label="acq_traj")
        x_offset = (acq_num - reg_num) // 2
        plt.plot(
            np.arange(x_offset, x_offset + reg_num), obj_traj, "o-", label="obj_traj"
        )
        plt.legend()
        plt.title("Trajectory before/after regridding")
        plt.show()

    if not Regrid_Ramp:
        obj_traj = acq_traj
        RO_num = acq_num
    else:
        RO_num = reg_num

# %%
class flag_util:
    def __init__(self, flags):
        self.flags = flags
    def is_flag_set(self, flag):
        return bool(self.flags & (1 << (flag - 1)))


def worker(tr):
    acq = dset.read_acquisition(tr)
    head = acq.getHead()
    return {
            'samples': head.number_of_samples,
            'channels': head.active_channels,
            'pe_line': head.idx.kspace_encode_step_1,
            'slice': head.idx.slice,
            'ref_idx': head.idx.user[4],
            'bval': head.idx.user[0],
            'average': head.idx.user[1],
            'contrast': head.idx.contrast,
            'repeat': head.idx.repetition,
            'bdir': head.idx.user[2],
            'flags': head.flags,
            # 你可以再提取需要的 flag 位，减少后续判断
        }
    

n_acq = dset.number_of_acquisitions()
with multiprocessing.Pool() as pool:
    bval_list = list(tqdm(pool.imap_unordered(worker, range(n_acq))))
    
# %% todo del bval bdir

def get_bval_bdir(tr):
    acq = dset.read_acquisition(tr)
    head = acq.getHead()
    bval = head.idx.user[0]
    bdir = head.idx.user[2]
    return bval, bdir

with multiprocessing.Pool() as pool:
    bval_bdir_list = list(tqdm(pool.imap_unordered(get_bval_bdir, range(n_acq))))

# %%
samples_set = set()
channels = set()
pe_line_set = set()
slice_set = set()
ref_idx_set = set()
bval_set = set()
average_set = set()
contrast_set = set()
repeat_set = set()
bdir_set = set()
flags_set = set()
for r in tqdm(bval_list):
    samples_set.add(r['samples'])
    channels.add(r['channels'])
    pe_line_set.add(r['pe_line'])
    slice_set.add(r['slice'])
    ref_idx_set.add(r['ref_idx'])
    bval_set.add(r['bval'])
    average_set.add(r['average'])
    contrast_set.add(r['contrast'])
    repeat_set.add(r['repeat'])
    bdir_set.add(r['bdir'])
    flags_set.add(r['flags'])

# %%
print(f"samples_set: {samples_set}")
print(f"channels: {channels}")
print(f"pe_line_set: {pe_line_set}")
print(f"slice_set: {slice_set}")
print(f"ref_idx_set: {ref_idx_set}")
print(f"bval_set: {bval_set}")
print(f"average_set: {average_set}")
print(f"contrast_set: {contrast_set}")
print(f"repeat_set: {repeat_set}")
print(f"bdir_set: {bdir_set}")
print(f"flags_set: {len(flags_set)}")

# %% ==================== 第一遍扫描：确定各维度大小 ====================

# lMaxPELine_IMG = 2 * len(l_curr["slc_ref"]["kspace_encode_step_1"])
bval = ["b0"] + [f"b{i}" for i in range(1, 41)]
num_b_vals = 41

lMaxSamples_PPA_REF = 0
lMaxPELine_PPA_REF = 0
lMaxSlcNo_PPA_REF = 0
lMaxRefIdx_PPA_REF = 0
lMaxRefIdx_PPA_PEOFF = 0

# EPI IMG DATA
lMaxBvalNo_1 = 0

lMaxChaNo = channels.pop()
channels.add(lMaxChaNo)
lMaxPELine_IMG = header.encoding[0].encodingLimits.kspace_encoding_step_1.center * 2
lMaxSlcNo = 0

lMaxAverageNo = np.zeros(num_b_vals, dtype=int)
lMaxContrast = np.zeros(num_b_vals, dtype=int)
lMaxRepeat = np.zeros(num_b_vals, dtype=int)
lMaxBdirNo = np.zeros(num_b_vals, dtype=int)

class DHL(Enum):
    DHL_EPI_PHASE_CORRECTION_PEOFF = 34
    DHL_EPI_IMG_DATA = 36
    DHL_EPI_SLICE_REF = 42


n_acq = dset.number_of_acquisitions()

cnt = defaultdict(int)
l_curr = defaultdict(lambda: defaultdict(set))

cnt = defaultdict(int)
l_curr = defaultdict(lambda: defaultdict(set))
for r in tqdm(bval_list):

    flag_util_obj = flag_util(r['flags'])
    iSamples = r['samples']
    iChannels = r['channels']
    lCurrPELine = r['pe_line']
    lCurrSlcNo = r['slice']
    lCurrRefIdx = r['ref_idx']

    lCurrBvalNo = r['bval']

    lCurrAverageNo = r['average']
    lCurrContrast = r['contrast']
    lCurrRepeat = r['repeat']
    lCurrBdirNo = r['bdir']

    flags = flag_util_obj.flags

    if flag_util_obj.is_flag_set(ismrmrd.ACQ_IS_NOISE_MEASUREMENT) and not flag_util_obj.is_flag_set(
        ismrmrd.ACQ_IS_RTFEEDBACK_DATA
    ):
        cnt["noise"] += 1
    elif flag_util_obj.is_flag_set(ismrmrd.ACQ_IS_PARALLEL_CALIBRATION) and not flag_util_obj.is_flag_set(
        DHL.DHL_EPI_PHASE_CORRECTION_PEOFF.value
    ):
        lMaxSamples_PPA_REF = iSamples
        lMaxPELine_PPA_REF = max(lMaxPELine_PPA_REF, lCurrPELine + 1)
        lMaxSlcNo_PPA_REF = max(lMaxSlcNo_PPA_REF, lCurrSlcNo + 1)
        lMaxRefIdx_PPA_REF = max(lMaxRefIdx_PPA_REF, lCurrRefIdx + 1)
        cnt["ppa_ref"] += 1
        l_curr["ppa_ref"]["slice"].add(lCurrSlcNo)
        l_curr["ppa_ref"]["kspace_encode_step_1"].add(lCurrPELine)
        l_curr["ppa_ref"]["refidx"].add(lCurrRefIdx)
    elif flag_util_obj.is_flag_set(ismrmrd.ACQ_IS_PARALLEL_CALIBRATION) and flag_util_obj.is_flag_set(
        DHL.DHL_EPI_PHASE_CORRECTION_PEOFF.value
    ):
        lMaxRefIdx_PPA_PEOFF = max(lMaxRefIdx_PPA_PEOFF, lCurrRefIdx + 1)
        cnt["ppa_peoff"] += 1
        l_curr["ppa_peoff"]["slice"].add(lCurrSlcNo)
        l_curr["ppa_peoff"]["kspace_encode_step_1"].add(lCurrPELine)
    elif not flag_util_obj.is_flag_set(ismrmrd.ACQ_IS_PARALLEL_CALIBRATION) and flag_util_obj.is_flag_set(
        DHL.DHL_EPI_PHASE_CORRECTION_PEOFF.value
    ):
        cnt["img_peoff"] += 1
        l_curr["img_peoff"]["slice"].add(lCurrSlcNo)
        l_curr["img_peoff"]["kspace_encode_step_1"].add(lCurrPELine)
        l_curr["img_peoff"]["refidx"].add(lCurrRefIdx)
    elif flag_util_obj.is_flag_set(DHL.DHL_EPI_SLICE_REF.value) and not flag_util_obj.is_flag_set(
        ismrmrd.ACQ_IS_PHASECORR_DATA
    ):
        cnt["slc_ref"] += 1
        l_curr["slc_ref"]["slice"].add(lCurrSlcNo)
        l_curr["slc_ref"]["kspace_encode_step_1"].add(lCurrPELine)
        l_curr["slc_ref"]["refidx"].add(lCurrRefIdx)
    elif flag_util_obj.is_flag_set(DHL.DHL_EPI_IMG_DATA.value):  # IMG data
        # IMG ks_data
        lMaxSlcNo = max(lMaxSlcNo, lCurrSlcNo + 1)
        lMaxBvalNo = max(lMaxBvalNo_1,lCurrBvalNo + 1)
        lMaxBvalNo_1 = lMaxBvalNo - 1
        lMaxAverageNo[lMaxBvalNo_1] = max(lMaxAverageNo[lMaxBvalNo_1],lCurrAverageNo + 1)     # averages  
        lMaxContrast[lMaxBvalNo_1] = max(lMaxContrast[lMaxBvalNo_1], lCurrContrast + 1)       # contrast (multi-echo)
        lMaxRepeat[lMaxBvalNo_1] =  max(lMaxRepeat[lMaxBvalNo_1], lCurrRepeat + 1)            # repeats
        lMaxBdirNo[lMaxBvalNo_1] = max(lMaxBdirNo[lMaxBvalNo_1],lCurrBdirNo + 1) 
        # todo ACQ_LASt_IN_SLICE
        cnt["img"] += 1
        l_curr["img"]["slice"].add(lCurrSlcNo)
        l_curr["img"]["kspace_encode_step_1"].add(lCurrPELine)
        l_curr["img"]["bvalno"].add(lCurrBvalNo)
    else:
        raise ValueError("Unknown acquisition type!")

if lMaxBvalNo != num_b_vals:
    raise ValueError("Mismatch in number of b-values!")

lMaxBdirNo = np.ones(num_b_vals, dtype=int)
# %%
print(f"Determined lMaxBvalNo: {lMaxBvalNo}")
print(f"Determined lMaxChaNo: {lMaxChaNo}")
print(f"Determined lMaxSlcNo: {lMaxSlcNo}")
print(f"Determined lMaxPELine_IMG: {lMaxPELine_IMG}")
for j in range(lMaxBvalNo):
    print(f"bval[{j:2d}]: ", end="\t")
    print(f"lMaxAverageNo[{j:2d}]: {lMaxAverageNo[j]}", end="\t")
    print(f"lMaxContrast[{j:2d}]: {lMaxContrast[j]}", end="\t")
    print(f"lMaxRepeat[{j:2d}]: {lMaxRepeat[j]}", end='\t')
    print(f"lMaxBdirNo[{j:2d}]: {lMaxBdirNo[j]}")

# %% 打印各类采集信息
s = sum(cnt.values())
s_uniq = 0
for key in cnt:
    print(f"Acquisition type: {key}")
    print(f"  Count: {cnt[key]}")
    mul = 1
    for dim in l_curr[key]:
        l_curr_key_idx = l_curr[key][dim]
        mul *= len(l_curr_key_idx)
        print(
            f"  {dim} size: {len(l_curr_key_idx)}, max {max(l_curr[key][dim])}, min {min(l_curr[key][dim])}"
        )
    if key == "noise":
        mul *= cnt[key]
    print(f"  Unique combinations: {mul}")
    s_uniq += mul
print(f"uniq acquisition counts: {s_uniq}")
print(f"Total acquisitions: {s}")
print(f"difference: {s - s_uniq}")

# %%==================== 分配内存 ====================
ks_data = []
for j in range(lMaxBvalNo):
    shape = (RO_num, lMaxChaNo, lMaxPELine_IMG, lMaxSlcNo,
             lMaxAverageNo[j], lMaxContrast[j], lMaxRepeat[j], lMaxBdirNo[j])
    ks_data.append(np.zeros(shape, dtype=np.complex64))

ks_data_rpflag = np.zeros((lMaxPELine_IMG,), dtype=np.single)


ppa_ref = np.zeros((lMaxSamples_PPA_REF,
                    lMaxChaNo, lMaxPELine_PPA_REF, lMaxSlcNo_PPA_REF, lMaxRefIdx_PPA_REF), dtype=np.complex64)
ppa_ref_rpflag = np.zeros((lMaxPELine_PPA_REF, lMaxRefIdx_PPA_REF), dtype=np.single)

ppa_ref_peoff = np.zeros((lMaxSamples_PPA_REF,
                         lMaxChaNo, lMaxPELine_PPA_REF, lMaxSlcNo_PPA_REF, lMaxRefIdx_PPA_PEOFF), dtype=np.complex64)
ppa_ref_peoff_rpflag = np.zeros((lMaxPELine_PPA_REF, lMaxRefIdx_PPA_PEOFF), dtype=np.single)

# ks_data_peoff
lMaxSlcNo_IMG_PEOFF = len(l_curr["img_peoff"]["slice"])
lMaxRefIdx_IMG_PEOFF = len(l_curr["img_peoff"]["refidx"])
ks_data_peoff = np.zeros(
    (
        RO_num,
        iChannels,
        lMaxPELine_IMG,
        lMaxSlcNo_IMG_PEOFF,
    ),
    dtype=np.complex64,
)
ks_data_peoff_rpflag = np.zeros(
    (
        lMaxPELine_IMG,
        lMaxRefIdx_IMG_PEOFF,
    ),
    dtype=np.int8,
)
# slice_ref
lMaxRefIdx_SLICE_REF = len(l_curr["slc_ref"]["refidx"])
slice_ref = np.zeros(
    (
        RO_num,
        iChannels,
        lMaxPELine_IMG,
        len(l_curr["slc_ref"]["slice"]),
        lMaxRefIdx_SLICE_REF,
    ),
    dtype=np.complex64,
)
slice_ref_rpflag = np.zeros(
    (
        lMaxPELine_IMG,
        lMaxRefIdx_SLICE_REF,
    ),
    dtype=np.int8,
)

# %%
print(f"len(ks_data): {len(ks_data)}")
print("RO, CH, PE, SLC, AVERAGE, CONTRAST, REPEAT, BDIR")
print(f"ppa_ref shape: {ppa_ref.shape}")
print(f"ppa_ref_rpflag shape: {ppa_ref_rpflag.shape}")
print(f"ppa_ref_peoff shape: {ppa_ref_peoff.shape}")
print(f"ppa_ref_peoff_rpflag shape: {ppa_ref_peoff_rpflag.shape}")
print(f"ks_data[0] shape: {ks_data[0].shape}")
print(f"ks_data_rpflag shape: {ks_data_rpflag.shape}")
print(f"ks_data_peoff shape: {ks_data_peoff.shape}")
print(f"ks_data_peoff_rpflag shape: {ks_data_peoff_rpflag.shape}")
print(f"slice_ref shape: {slice_ref.shape}")
print(f"slice_ref_rpflag shape: {slice_ref_rpflag.shape}")

for ii in range(41):
    print(f"ks_data[{ii}] shape: {ks_data[ii].shape}")

# %%
def regridding(data) -> np.array:
    if is_regridding and Regrid_Ramp:
        data_regrid = np.zeros((RO_num, iChannels), dtype=np.complex64)
        for ch in range(iChannels):
            f = interp1d(
                acq_traj,
                data[:, ch],
                kind="cubic",
                fill_value="extrapolate",
                bounds_error=False,
            )
            data_regrid[:, ch] = f(obj_traj)
        data_use = data_regrid
    else:
        data_use = data
    return data_use


# %%
def process_acquisition(tr):
    acq = dset.read_acquisition(tr)
    head = acq.getHead()
    data = acq.data.T
    # readout reversal
    if head.is_flag_set(ismrmrd.ACQ_IS_REVERSE):
        data = data[::-1, :]

    iSamples = head.number_of_samples
    iChannels = head.active_channels
    lCurrPELine = head.idx.kspace_encode_step_1
    lCurrSlcNo = head.idx.slice
    lCurrRefIdx = head.idx.user[4]
    
    lCurrBvalNo = head.idx.user[0]

    data_flag_type = None

    if head.is_flag_set(ismrmrd.ACQ_IS_NOISE_MEASUREMENT) and not head.is_flag_set(
        ismrmrd.ACQ_IS_RTFEEDBACK_DATA
    ):
        return None
    elif head.is_flag_set(ismrmrd.ACQ_IS_PARALLEL_CALIBRATION) and not head.is_flag_set(
        DHL.DHL_EPI_PHASE_CORRECTION_PEOFF.value
    ):
        # pparef
        # ppa_ref[:, :, lCurrPELine, lCurrSlcNo, lCurrRefIdx] = data
        # ppa_ref_rpflag[lCurrPELine, lCurrRefIdx] = -1 if head.is_flag_set(ismrmrd.ACQ_IS_REVERSE) else 1
        # return ("ppa_ref", data, lCurrPELine, lCurrSlcNo, lCurrRefIdx,
        #         -1 if head.is_flag_set(ismrmrd.ACQ_IS_REVERSE) else 1)
        data_use = data # no regridding for ppa_ref
        data_flag_type = "ppa_ref"
    elif head.is_flag_set(ismrmrd.ACQ_IS_PARALLEL_CALIBRATION) and head.is_flag_set(
        DHL.DHL_EPI_PHASE_CORRECTION_PEOFF.value
    ):
        # pparef_nav
        # ppa_ref_peoff[:, :, lCurrPELine, lCurrSlcNo, lCurrRefIdx] = data
        # ppa_ref_peoff_rpflag[lCurrPELine, lCurrRefIdx] = -1 if head.is_flag_set(ismrmrd.ACQ_IS_REVERSE) else 1
        # return ("ppa_ref_peoff", data, lCurrPELine, lCurrSlcNo, lCurrRefIdx,
        #         -1 if head.is_flag_set(ismrmrd.ACQ_IS_REVERSE) else 1)
        data_use = data # no regridding for ppa_ref_peoff
        data_flag_type = "ppa_ref_peoff"
    elif not head.is_flag_set(ismrmrd.ACQ_IS_PARALLEL_CALIBRATION) and head.is_flag_set(
        DHL.DHL_EPI_PHASE_CORRECTION_PEOFF.value
    ):
        # mbref_nav ks_data_peoff
        data_use = regridding(data)
        # ks_data_peoff[:, :, lCurrPELine, lCurrSlcNo] = data_use
        # ks_data_peoff_rpflag[lCurrPELine, lCurrRefIdx] = (
        #     -1 if head.is_flag_set(ismrmrd.ACQ_IS_REVERSE) else 1
        # )
        # return ("ks_data_peoff", data_use, lCurrPELine, lCurrSlcNo,lCurrRefIdx,
        #         -1 if head.is_flag_set(ismrmrd.ACQ_IS_REVERSE) else 1)
        data_flag_type = "ks_data_peoff"
    elif head.is_flag_set(DHL.DHL_EPI_SLICE_REF.value) and not head.is_flag_set(
        ismrmrd.ACQ_IS_PHASECORR_DATA
    ):
        # mbref
        data_use = regridding(data)
        # slice_ref[:, :, lCurrPELine, lCurrSlcNo, lCurrRefIdx] = data_use
        # slice_ref_rpflag[lCurrPELine, lCurrRefIdx] = (
        #     -1 if head.is_flag_set(ismrmrd.ACQ_IS_REVERSE) else 1
        # )
        # return ("slice_ref", data_use, lCurrPELine, lCurrSlcNo, lCurrRefIdx,
        #         -1 if head.is_flag_set(ismrmrd.ACQ_IS_REVERSE) else 1)
        data_flag_type = "slice_ref"
    elif head.is_flag_set(DHL.DHL_EPI_IMG_DATA.value):  
        # IMG ks_data
        data_use = regridding(data)
        # ks_data[lCurrBvalNo][:, :, lCurrPELine, lCurrSlcNo,
        #                        lCurrAverageNo, lCurrContrast,
        #                        lCurrRepeat, lCurrBdirNo] = data_use
        # ks_data_rpflag[lCurrPELine] = -1 if head.is_flag_set(ismrmrd.ACQ_IS_REVERSE) else 1
        # return ("ks_data", data_use, lCurrBvalNo, lCurrPELine, lCurrSlcNo,
        #         lCurrAverageNo, lCurrContrast, lCurrRepeat, lCurrBdirNo,
        #         -1 if head.is_flag_set(ismrmrd.ACQ_IS_REVERSE) else 1)
        data_flag_type = "ks_data"
    else:
        raise ValueError("Unknown acquisition type!")
    return (data_flag_type, data_use, lCurrPELine, lCurrSlcNo, lCurrRefIdx,
            -1 if head.is_flag_set(ismrmrd.ACQ_IS_REVERSE) else 1, lCurrBvalNo)


# 并行执行
with multiprocessing.Pool() as pool:
    results_k = list(tqdm(pool.imap_unordered(process_acquisition, range(n_acq))))
    

# %%
for tr in tqdm(range(n_acq)):
    # acq = dset.read_acquisition(tr)
    # head = acq.getHead()
    # data = acq.data.T
    # # readout reversal
    # if head.is_flag_set(ismrmrd.ACQ_IS_REVERSE):
    #     data = data[::-1, :]

    # iSamples = head.number_of_samples
    # iChannels = head.active_channels
    # lCurrPELine = head.idx.kspace_encode_step_1
    # lCurrSlcNo = head.idx.slice
    # lCurrRefIdx = head.idx.user[4]
    
    if results_k[tr] is None:
        continue
    
    data_flag_type, data_use, lCurrPELine, lCurrSlcNo, lCurrRefIdx, rp_flag, lCurrBvalNo = results_k[tr]

    match data_flag_type:
        case "ppa_ref":
            ppa_ref[:, :, lCurrPELine, lCurrSlcNo, lCurrRefIdx] = data_use
            ppa_ref_rpflag[lCurrPELine, lCurrRefIdx] = rp_flag
        case "ppa_ref_peoff":
            ppa_ref_peoff[:, :, lCurrPELine, lCurrSlcNo, lCurrRefIdx] = data_use
            ppa_ref_peoff_rpflag[lCurrPELine, lCurrRefIdx] = rp_flag
        case "ks_data_peoff":
            ks_data_peoff[:, :, lCurrPELine, lCurrSlcNo] = data_use
            ks_data_peoff_rpflag[lCurrPELine, lCurrRefIdx] = rp_flag
        case "slice_ref":
            slice_ref[:, :, lCurrPELine, lCurrSlcNo, lCurrRefIdx] = data_use
            slice_ref_rpflag[lCurrPELine, lCurrRefIdx] = rp_flag
        case "ks_data":
            lCurrBdirNo = 0
            ks_data[lCurrBvalNo][:, :, lCurrPELine, lCurrSlcNo,
                                   lCurrAverageNo, lCurrContrast,
                                   lCurrRepeat, lCurrBdirNo] = data_use
            ks_data_rpflag[lCurrPELine] = rp_flag
        case _:
            raise ValueError("Unknown acquisition type!")


# %%
fig, ax = plt.subplots(1, 2, figsize=(10, 5))
plt.title('k-space data (magnitude)')
plt_imshow_abs(ks_data[0][:,0,:,16,0,0,0,0], ax=ax[0])

plt.title('img-space data (magnitude)')
fft_show(ks_data[0][:,0,:,16,0,0,0,0], ax=ax[1])
# %%

res_grappa = grappa(ks_data[0][:,:,:,16,0,0,0,0], ppa_ref[:,:,40:,35, 0], 
                    kernel_size, coil_axis=1, lamda=0.01,
        memmap=False)
# %%
fft_show(res_grappa[:,0,:])
# %%
fft_show(slice_ref[:,0,:,30,0])

# %% ngc demo
sio.savemat('slice_ref_for_ngc.mat', {'slice_ref': slice_ref, 'ks_data_peoff': ks_data_peoff})

# %%
from pygrappa import grappa

kernel_size = (5, 5)
res_grappa = grappa(slice_ref[:,:,:,35,0], ppa_ref[:,:,40:,35, 0], 
                    kernel_size, coil_axis=1, lamda=0.01,
        memmap=False)
# %%
fft_show(res_grappa[:,0,:])
# %%
fft_show(slice_ref[:,0,:,34,0])
# %%
fft_show(res_ngc_demo[...,0])
# %%
res_grappa = grappa(res_ngc_demo[...,0], np.transpose(ppa_ref[:,:,40:,34, 0], (0,2,1)), 
                    kernel_size, coil_axis=1, lamda=0.01,
        memmap=False)
fft_show()
# %%
os.environ["BART_TOOLBOX_PATH"] = "/data/users/cyang/src/bart"
# run '../../src/bart/startup.py'

# %%
fft_show(slice_ref[:,0,:,40,0])
# %%
aslice = slice_ref[:,0,:,40,0]
img1 = bart(1, 'fft -i -u 3', aslice)
img2 = np.fft.ifftshift(np.fft.ifft2(np.fft.ifftshift(aslice, axes=0)), axes=0)
img3 = torch.fft.ifftshift(torch.fft.ifft2(torch.fft.ifftshift(torch.from_numpy(aslice))).to(torch.complex64))
plt.subplot(2,3,1)
plt.imshow(abs(img1), cmap='gray')
plt.title('BART iFFT along RO')
plt.subplot(2,3,2)
plt.imshow(abs(img2), cmap='gray')
plt.title('NumPy iFFT along RO')
plt.subplot(2,3,3)
plt.imshow(abs(img3), cmap='gray')
plt.title('NumPy iFFT 2D')
plt.subplot(2,3,4)
plt.hist(abs(img1.flatten()), bins=100)
plt.title('BART iFFT Histogram')
plt.subplot(2,3,5)
plt.hist(abs(img2.flatten()), bins=100)
plt.title('NumPy iFFT Histogram')
plt.show()
print(f"mse: {np.mean((abs(img1)-abs(img2))**2)}")
def pixel_level_similarity(img1, img2):
    """
    像素级相似度计算
    适用于: 对齐良好的同源图像
    """
    # 1. 均方误差 (MSE) - 越小越好
    mse = np.mean((img1 - img2) ** 2)
    
    # 确保图像尺寸相同
    # 2. 结构相似性指数 (SSIM) - [-1, 1], 越大越好
    # 考虑亮度、对比度、结构
    ssim_value, ssim_map = ssim(img1, img2, 
                                 data_range=img2.max()-img2.min(),
                                 full=True,
                                 win_size=11 if min(img1.shape[:2]) >= 11 else 3,
                                 channel_axis=2 if len(img1.shape) == 3 else None)
    
    # 3. 峰值信噪比 (PSNR) - 越大越好
    psnr_value = psnr(img1, img2, data_range=img2.max()-img2.min())
    
    # 4. 平均绝对误差 (MAE)
    mae = np.mean(np.abs(img1 - img2))
        # 5. 互相关 (Cross-Correlation) - [-1, 1], 越大越好
    cc = np.corrcoef(img1.flatten(), img2.flatten())[0, 1]
    
    return {
        'MSE': mse,
        'SSIM': ssim_value,
        'PSNR': psnr_value,
        'MAE': mae,
        'Correlation': cc,
        'SSIM_Map': ssim_map
    }
d_pixel = pixel_level_similarity(abs(img1), abs(img2)) 
print(f"MSE: {d_pixel['MSE']}")
print(f"SSIM: {d_pixel['SSIM']}")
print(f"PSNR: {d_pixel['PSNR']}")
print(f"MAE: {d_pixel['MAE']}")
print(f"Correlation: {d_pixel['Correlation']}")
plt.imshow(d_pixel['SSIM_Map'], cmap='gray')
plt.title('SSIM Map')
plt.colorbar()
plt.show()
# %%
fft_show(slice_ref[:,0,:121,40,0])
# %%
fft_show(ks_data_peoff[:,0,:,10])
# %%
k_rawdata = []
for ii in range(lMaxBvalNo):
    current_ks = torch.from_numpy(ks_data[ii]).cuda()

    fft_show(ks_data[ii][:,0,:,16,0,0,0,0])

    # iFFT along readout
    iks_data = ifftc(current_ks)

    # 裁剪 oversampling（从 1/4 到 3/4）
    ro_start = RO_num // 4
    ro_end = 3 * RO_num // 4
    cropped = iks_data[ro_start:ro_end, :, :, :, :, :, :, :]

    # FFT back to k-space
    rawdata = fftc(cropped)
    if rawdata.dim() > 5: 
        logging.warning(f"shape={rawdata.shape}, more than 5 dimensions in rawdata, check data format!")
        rawdata = rawdata.squeeze()

    # 后续 permute 对应 torch.permute
    if bval[ii] == 'b0':
        rawdata = rawdata.permute(0, 2, 1, 3)               # ROk, PE, CH, SLC
    else:
        rawdata = rawdata.permute(0, 2, 1, 3, 4)            # ROk, PE, CH, SLC, DIR
    
    rawdata_cpu = rawdata.cpu().numpy()    
    debug = True
    if debug:
        if bval[ii] == 'b0':
            fft_show(rawdata_cpu[:,:,0,16])
        else:
            fft_show(rawdata_cpu[:,:,0,16,0])

    k_rawdata.append(rawdata_cpu)

if ppa_ref.size == 0:
    raise ValueError("ppa_ref is empty!")

ppa_ref_torch = torch.from_numpy(ppa_ref).cuda()
ik_ppa_ref = ifftc(ppa_ref_torch)
RO,_,_,_,_ = ik_ppa_ref.shape
pparef = fftc(ik_ppa_ref[RO//4:3*RO//4, ...])
pparef = pparef.cpu().numpy()   # ROk, CH, PE, SLC, REFIDX
logging.info(f"pparef shape: {pparef.shape}")

ppa_ref_peoff_torch = torch.from_numpy(ppa_ref_peoff).cuda()
ik_ppa_ref_peoff = ifftc(ppa_ref_peoff_torch)
RO,_,_,_,_ = ik_ppa_ref_peoff.shape
pparef_nav = fftc(ik_ppa_ref_peoff[RO//4:3*RO//4, ...])
pparef_nav = pparef_nav.cpu().numpy()   # ROk, CH, PE, SLC, REFIDX
logging.info(f"pparef_nav shape: {pparef_nav.shape}")

# 处理 slice_ref (mbref)
if slice_ref.size == 0:
    raise ValueError("slice_ref is empty!")

slice_ref_torch = torch.from_numpy(slice_ref).cuda()
ik_slice_ref = ifftc(slice_ref_torch)
mbref = fftc(ik_slice_ref[RO_num//4:3*RO_num//4, ...])
# mbref = mbref.permute(0, 2, 1, 3, 4)   # ROk, PE, CH, SLC, REFIDX
mbref = mbref.cpu().numpy()
logging.info(f"mbref shape: {mbref.shape}")

# 处理 ks_data_peoff (mbref_nav)
if ks_data_peoff.size == 0:
    raise ValueError("ks_data_peoff is empty!")

ks_data_peoff_torch = torch.from_numpy(ks_data_peoff).cuda()
iks_data_peoff = ifftc(ks_data_peoff_torch)
mbref_nav = fftc(iks_data_peoff[RO_num//4:3*RO_num//4, ...])
mbref_nav = mbref_nav.cpu().numpy()   # ROk, CH, PE, SLC
logging.info(f"mbref_nav shape: {mbref_nav.shape}")

AccZ = 1
rawdata_nav = np.zeros((RO_num//2, lMaxChaNo, lMaxPELine_IMG, lMaxSlcNo_IMG_PEOFF // AccZ), dtype=np.complex64)
for iz in range(AccZ):
    rawdata_nav += mbref_nav[:, :, :, iz * (lMaxSlcNo_IMG_PEOFF // AccZ):(iz+1) * (lMaxSlcNo_IMG_PEOFF // AccZ)]

# rpflag 等保持不变
rawdata_rpflag = ks_data_rpflag
rawdata_nav_rpflag = ks_data_peoff_rpflag
mbref_rpflag = slice_ref_rpflag


# %%
ppa_ref_dict = {
    'pparef': pparef,
    'pparef_nav': pparef_nav,
    'pparef_rpflag': ppa_ref_rpflag,
    'pparef_nav_rpflag': ppa_ref_peoff_rpflag
}
sio.savemat('epi_dti_pparef2.mat', ppa_ref_dict)
# %%

save_dict = {
    'k_rawdata': k_rawdata,
    'mbref': mbref,
    'mbref_nav': mbref_nav,
    'rawdata_nav': rawdata_nav,
    'rawdata_rpflag': rawdata_rpflag,
    'rawdata_nav_rpflag': rawdata_nav_rpflag,
    'mbref_rpflag': mbref_rpflag
}

sio.savemat('epi_dti.mat', save_dict)
# %% ================= 载入 epi_dti_pparef.mat 并展示 ===================
epi_dti_pparef = sio.loadmat('epi_dti_pparef2.mat')
# %%
pparef = epi_dti_pparef['pparef']
pparef_nav = epi_dti_pparef['pparef_nav']
ppa_ref_rpflag = epi_dti_pparef['pparef_rpflag']
ppa_ref_peoff_rpflag = epi_dti_pparef['pparef_nav_rpflag']
# %%
pparef = torch.from_numpy(epi_dti_pparef['pparef']).cuda()
pparef_nav = torch.from_numpy(epi_dti_pparef['pparef_nav']).cuda()
pparef_rpflag = torch.from_numpy(epi_dti_pparef['pparef_rpflag']).cuda()
pparef_nav_rpflag = torch.from_numpy(epi_dti_pparef['pparef_nav_rpflag']).cuda()
# %% pparef
print(f"pparef shape: {pparef.shape}")
print(f"pparef_nav shape: {pparef_nav.shape}")
print(f"pparef_rpflag shape: {pparef_rpflag.shape}")
print(f"pparef_nav_rpflag shape: {pparef_nav_rpflag.shape}")
plt.figure(figsize=(12,8))
plt.subplot(2,2,1)
plt.imshow(abs(pparef[:,0,64:,35,0].cpu().numpy()))
plt.subplot(2,2,2)
plt.imshow(abs(ifft2c(pparef[:,0,64:,35,0]).cpu().numpy()))
plt.subplot(2,2,3)
plt.imshow(abs(pparef_nav[:,0,64:,10].cpu().numpy()))
plt.xlabel('PE-ky')
plt.ylabel('RO-kx')
plt.subplot(2,2,4)
plt.imshow(abs(ifft2c(pparef_nav[:,0,64:,10]).cpu().numpy()))
plt.show()
# $$ ngc
k_pparef_ngc = sio.loadmat('../k_pparef_ngc.mat')['k_pparef_ngc']
# %%
plt.subplot(211)
plt.imshow(abs(k_pparef_ngc[:,64:,0,10]))
plt.subplot(212)
plt.imshow(abs(ifft2c(torch.from_numpy(k_pparef_ngc[:,64:,0,10])).cpu().numpy()))
# %%
plt.subplot(211)
plt.imshow(abs(k_pparef_ngc[:,64:,0,35]))
plt.subplot(212)
plt.imshow(abs(ifft2c(torch.from_numpy(k_pparef_ngc[:,64:,0,35])).cpu().numpy()))
# %% pparef nav
plt.plot(pparef_nav[:,0,80,10].cpu().numpy().real, label='Real')
plt.plot(pparef_nav[:,0,80,10].cpu().numpy().imag, label='Imag')
plt.plot(pparef_nav[17,0,:,10].cpu().numpy().real, label='Real PE=0')
plt.plot(pparef_nav[17,0,:,10].cpu().numpy().imag, label='Imag PE=0')
plt.legend()
plt.title('pparef_nav k-space data (CH=0)')
plt.show()
# %%
for i in range(12, 24, 2):
    plt.plot(pparef_nav[i,0,:,10].cpu().numpy().real, label=f'Real RO={i}')
plt.legend()
plt.title('pparef_nav k-space data (CH=0)')
plt.show()
# %% ================== 载入 epi_dti.mat 并展示 ===================
epi_dti = sio.loadmat('epi_dti.mat')
# %%
mbref = torch.from_numpy(epi_dti['mbref']).cuda()
mbref_nav = torch.from_numpy(epi_dti['mbref_nav']).cuda()
# %%
plt.figure(figsize=(12,12))
plt.subplot(2,2,1)
plt.imshow(abs(mbref[:,:,0,35,0].cpu().numpy()))
plt.subplot(2,2,2)
plt.imshow(abs(ifft2c(mbref[:,:,0,35,0]).cpu().numpy()))
plt.subplot(2,2,3)
plt.imshow(abs(mbref_nav[:,:,0,10].cpu().numpy()))
plt.subplot(2,2,4)
plt.imshow(abs(ifft2c(mbref_nav[:,:,0,10]).cpu().numpy()))
plt.show()
# %%
img_ = abs(ifft2c(mbref[:,:,0,:,0]).cpu().numpy()).transpose(2,0,1)
if img_.shape[0] != 100:
    raise ValueError(f"Expected 100 slices for montage! Actual shape: {img_.shape}")
plt.figure(figsize=(100,100))
plt.imshow(montage(img_, grid_shape=(10,10)))
# %%
plt.figure(figsize=(15,15))
plt.imshow(montage(abs(ifft2c(mbref_nav[:,:,0,:]).cpu().numpy()).transpose(2,0,1), grid_shape=(5,5)))
# %%
# b0_data = k_rawdata[0]
k_mbref = mbref.permute(0, 2, 1, 3, 4)   # ROk, PE, CH, SLC, REFIDX
k_mbref_nav = mbref_nav.permute(0, 2, 1, 3)   # ROk, PE, CH, SLC
# %%