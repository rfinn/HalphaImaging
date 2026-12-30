# Blank BOK cores: steps to run on draco

Nothing here changes existing coadds, weights, cutouts or catalogs. Use the Python environment you normally use for the coadds.

## 0. Get the branch

On your laptop:

    cd ~/github/HalphaImaging
    git push -u origin fix-bok-blank-cores

On draco:

    cd ~/github/HalphaImaging
    git status --short

If a line starts with anything other than `??`, stop: that file has uncommitted changes to commit first. Otherwise:

    git fetch origin
    git switch --track origin/fix-bok-blank-cores

To go back later: `git switch main`.

> **Result, 2026-12-30:** the first 18 galaxies have truly saturated cores in every 120 s r exposure, and there are no short BOK exposures. A rebuild with `--keepdq` can't recover the core flux, so skip steps 2 and 3 for these galaxies and flag them instead.

## 1. Read-only check: why were the cores flagged?

    mkdir -p ~/bok_check && cd ~/bok_check
    python ~/github/HalphaImaging/python3/BOK_check_blank_cores.py \
        --galaxies ~/github/HalphaImaging/docs/bok_blank_core_positions.csv \
        --indir /data-pool/Halpha/processed/BOK2021-22 \
        --coadddir /data-pool/Halpha/coadds-v20260330

This covers every catalog observation with zero-weight r pixels inside the galaxy ellipse. It saves `blank_core_check.txt` and a summary table, `blank_core_check.csv`, in `~/bok_check`. Add `--only VFID2648` to try one first.

| Flag in the core | Meaning | Codes to keep in step 2 |
|---|---|---|
| 5 or 7 | Core mistaken for a cosmic ray, or for a change between exposures | that code |
| 3, core still sharply peaked | Flagged as saturated, but the counts may be usable | 3 |
| none, and the coadd line says most zero-weight pixels have flux exactly 0 | SWarp's CLIPPED combine rejected them, not the flags | stop here; this needs a different fix |
| 3, core flat (many pixels within 3% of the peak) | Really saturated: the flux is lost | none; use short exposures or another telescope |

## 2. Rebuild one pointing in a new directory (VFID2704, which contains VFID2648)

Set KEEP to the codes chosen in step 1.

    KEEP="3"
    IN=/data-pool/Halpha/processed/BOK2021-22
    OUT=/data-pool/Halpha/processed/BOK_keepdq_test
    mkdir $OUT && cd $OUT
    cp $IN/VFID2704_r $IN/VFID2704_Ha4 $IN/VFID2704_r_weights $IN/VFID2704_Ha4_weights .

    # link the inputs, but NOT the old zmksb*.weight.fits files
    for z in $(cat VFID2704_r VFID2704_Ha4); do
        k=${z#zm}
        ln -s $IN/$z $IN/${k/ooi/oow} $IN/${k/ooi/ood} .
        ln -s $IN/${z%.fits}.head .
    done

    # make new weights, then coadd r and Halpha
    for z in $(cat VFID2704_r VFID2704_Ha4); do
        python ~/github/HalphaImaging/python3/BOK_run_swarp.py --combinemasks --onetarget ${z#zm} --keepdq $KEEP
    done
    python ~/github/HalphaImaging/python3/BOK_run_swarp.py --swarp --onetarget VFID2704_r

Compare with the current coadd:

    cd ~/bok_check
    python ~/github/HalphaImaging/python3/BOK_check_blank_cores.py --only VFID2648 \
        --galaxies ~/github/HalphaImaging/docs/bok_blank_core_positions.csv \
        --indir /data-pool/Halpha/processed/BOK2021-22 \
        --coadddir /data-pool/Halpha/processed/BOK_keepdq_test --out after.txt

"Zero-weight pixels near center" should drop to 0 or close to it. Also look at the core and a few bright stars in ds9.

If `mkdir` says the directory exists, stop and pick another name. The script skips any weight file that is already there.

## 3. After the test looks right

1. Rebuild the other affected pointings the same way, into a new coadd directory.
2. Rerun getzp and the filter ratios on the new coadds. The weights change which stars are used, so the zeropoints can shift.
3. Run `get_cutouts` into a new output directory, for every galaxy in the rebuilt pointings. This remakes the r, Halpha and CS-ZP cutouts. Then remake CS-gr.
4. Run `run_analysis` with the radius fix (hapy branch `fix-enclosed-light-radii`), then merge the results.
