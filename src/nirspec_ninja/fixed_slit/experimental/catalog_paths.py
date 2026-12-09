"""Locate current catalog metadata while supporting older assessment folders."""
from pathlib import Path

def metadata_path(root,name):
    root=Path(root)
    return root/'metadata'/name if (root/'metadata').is_dir() else root/name

def fit_mask_path(root,source):
    root=Path(root)
    return root/'metadata/fit_masks'/(source+'_fit_masks.json') if (root/'metadata').is_dir() else root/(source+'_fit_masks.json')
