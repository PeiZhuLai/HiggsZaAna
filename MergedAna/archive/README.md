Retired scripts, kept for reference only. Nothing in the current chain calls them.

| script | what it was | replaced by |
|---|---|---|
| fit_signal.py, prep_bkg_data.py, build_bkg_ws.py, run_limits_merged.sh | first standalone RooFit limit prototype | 1_grand_merged.sh (flashggFinalFit) |
| remerge_data_friend.py | re-merge of the data friends without lepton cleaning | prod_lepclean/remerge_check.py |

They read parquet_friend, the production without photon-lepton cleaning.
