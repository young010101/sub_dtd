from bart import bart
import matplotlib.pyplot as plt
import plot_utils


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


def pipe(mbref_slc_bart, debug=True):
    mbref_sens = bart(1, 'ecalib -m1', mbref_slc_bart)
    if debug:
        print(mbref_sens.shape)
        plot_utils.show_imgs(abs(mbref_sens.squeeze().transpose(2,0,1)))
    #   , ncols=4, titles=[f"Coil {i}" for i in range(mbref_sens.shape[3])])

    rec_ESPIRiT_full_mbref = bart(1, 'pics -S -e -l2 -r0.01', mbref_slc_bart, mbref_sens)
    if debug:
        print(rec_ESPIRiT_full_mbref.shape)
        # plot_utils.show_imgs(abs(rec_ESPIRiT_full_mbref[None,...]))
        plt.imshow(abs(rec_ESPIRiT_full_mbref), cmap='gray')
        plt.colorbar()


    rec_SMSNLINV_full_mbref = bart(1, "nlinv -S -i 9", mbref_slc_bart)
    if debug:
        print(rec_SMSNLINV_full_mbref.shape)
        # show_imgs(abs(rec_SMSNLINV_full_mbref[None, ...]))
        plt.imshow(abs(rec_SMSNLINV_full_mbref), cmap='gray')
        plt.colorbar()
