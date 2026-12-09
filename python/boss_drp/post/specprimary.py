from boss_drp.utils.parquet.utils import fill_null_safe
from boss_drp.utils.splog import splog

import numpy as np
import pyarrow.compute as pc

class SpecPrimary:
    def __init__(self):
        self.counts = {}
        self.best = {}
        self.row_counter = 0

        # Latest-MJD mode
        self.keep_latest = False
        self.max_mjd = {}
        self.max_count = {}

    def compute(self, dataset, schema):
        # ============================================================
        # compute NSPECOBS + best row index
        # ============================================================
        self.counts = {}
        self.best = {}

        splog.info("Computing NSPECOBS and primary rows...")
        row_counter = 0

        for batch in dataset.to_batches():

            sdssid = fill_null_safe(batch["SDSS_ID"], "SDSS_ID", schema.column_meta)
            mjd = fill_null_safe(batch["MJD"], "MJD", schema.column_meta)

            sn = batch["SN_MEDIAN"]
            sn_arr = np.stack(sn.to_numpy(zero_copy_only=False), axis=0)
            lengths = pc.list_value_length(sn).to_numpy()
            if not np.all(lengths == lengths[0]):
                raise ValueError("Inconsistent list lengths in SN_MEDIAN")

            jfilt = 2 if lengths[0] != 1 else 0
            sn_r = sn_arr[:, jfilt]

            score = sn_r  

            for i in range(len(sdssid)):                
                sid = sdssid[i]
                try:
                    sid = sid.as_py()
                except:
                    pass

                if sid <= 0:
                    row_counter += 1
                    continue

                self.counts[sid] = self.counts.get(sid, 0) + 1
                s = score[i]
                m = mjd[i]

                current = self.best.get(sid)
                if current is None or (s > current[0]) or (s == current[0] and m > current[1]):
                    self.best[sid] = (s, m, row_counter)

                row_counter += 1

        splog.info(f"Tracked {len(self.counts):,} unique SDSS_ID")

    def set_latest_info(self, max_mjd, max_count):
        """
        Enable latest-MJD mode.
        """
        self.keep_latest = True
        self.max_mjd = max_mjd
        self.max_count = max_count

    def set(self, arr, nrows):
        """
        Populate SPECPRIMARY and NSPECOBS.

        Behavior depends on self.keep_latest.
        """

        sdssid = arr["SDSS_ID"]

        try:
            sdssid = sdssid.to_numpy(zero_copy_only=False)
        except:
            pass

        nspecobs = np.zeros(nrows, dtype=np.int16)
        specprimary = np.zeros(nrows, dtype=np.int16)

        valid_mask = sdssid > 0

        if self.keep_latest:

            # Every retained row is at the maximum MJD,
            # so every valid row is primary.
            specprimary[valid_mask] = 1

            valid_ids = sdssid[valid_mask]

            nspecobs[valid_mask] = [
                self.max_count[sid]
                for sid in valid_ids
            ]

        else:

            batch_rows = np.arange(
                self.row_counter,
                self.row_counter + nrows
            )

            if np.any(valid_mask):

                valid_ids = sdssid[valid_mask]

                nspecobs[valid_mask] = [
                    self.counts[sid]
                    for sid in valid_ids
                ]

                best_rows = np.array([
                    self.best[sid][2]
                    for sid in valid_ids
                ])

                specprimary[valid_mask] = (
                    batch_rows[valid_mask] == best_rows
                ).astype(np.int16)

            self.row_counter += nrows

        specprimary[~valid_mask] = -999
        nspecobs[~valid_mask] = -999

        arr["SPECPRIMARY"] = specprimary
        arr["NSPECOBS"] = nspecobs

        return arr

specprimary = SpecPrimary()
