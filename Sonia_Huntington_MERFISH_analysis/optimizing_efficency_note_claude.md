I measured the run that's going now. Each worker peaks at **about 100 GB**, and those are the medium-sized files (about 6–9 GB on disk). The server has 503 GB, and other processes are already using about 220 GB, so about 270 GB is free.

The risk is the order of the files. `groupby` sorts tasks by file name, so the two largest files (`08_03_2023__set3` and `__set4`, 12.7 GB each) come right after the two now running. They may well **run at the same time** and need about 150 GB each. That's around 300 GB, more than the 270 GB available.

I also need to correct what I said earlier. When the kernel kills an `mp.Pool` worker for running out of memory, `pool.map` doesn't stop: it **hangs forever** waiting for a result that never arrives. The log would then just stop, with no error.

## Fix 1: lower the peak in `process_sections`

Two changes cover most of it.

**a) Read text columns as categories directly.** At the moment `pd.read_parquet` first creates about 511M Python strings for `cell_id` and `gene`, and `.astype('category')` converts them afterwards. That intermediate step is most of the peak. pyarrow can read them as categories from the start:
```python
import pyarrow.parquet as pq

ds = pq.read_table(fl, columns=['global_x','global_y','global_z','gene','cell_id'],
                   read_dictionary=['gene','cell_id']).to_pandas()
ds = ds.astype({'global_x':'float32','global_y':'float32','global_z':'float32'})
```

**b) Stop making a second copy of the data in `fov_groups`.** Store row positions instead of DataFrames:
```python
fov_rows = ds.groupby('fov', sort=False, observed=True).indices      # fov -> row positions
...
fov_ds = ds.iloc[np.concatenate([fov_rows[x] for x in fovs])]        # replaces pd.concat([fov_groups[x] ...])
```
Also free the temporary arrays once `ds['fov']` is set: `del codes, uniques, fov_u, fov, is_bg, ii; gc.collect()`.

## Fix 2: make the run safe to restart

```python
from concurrent.futures import ProcessPoolExecutor, as_completed

def out_path(task):
    return f'{SAVE_ROOT_PATH}/density_based_clustering_fulldataset_celltype/{task["patient"]}_{os.path.splitext(task["sm_file"])[0]}.parquet'

if __name__ == '__main__':
    tasks, ibest_genes = prepare_tasks_SoniaMERFISH()
    tasks = [t for t in tasks if not os.path.exists(out_path(t))]                 # skip finished files
    sm_dir = ROOT_DATA_PATH + os.sep + 'Sonia_Huntington_MERFISH_SM' + os.sep
    tasks.sort(key=lambda t: os.path.getsize(sm_dir + t['sm_file']), reverse=True)  # biggest first
    with ProcessPoolExecutor(max_workers=2, max_tasks_per_child=1) as ex:
        futs = {ex.submit(process_sections, t, ibest_genes): t['sm_file'] for t in tasks}
        for f in as_completed(futs):
            try: f.result()
            except Exception as e: print(f'TASK FAILED {futs[f]}: {e!r}', flush=True)
```
Use `out_path(task)` inside `process_sections` as well, so both places build the same file name.
- **Skipping finished files** means that after a crash you rerun the same command and it continues where it stopped.
- **`ProcessPoolExecutor`** raises a `BrokenProcessPool` error when a worker is killed, so a crash shows up in the log instead of hanging. `max_tasks_per_child` needs Python 3.11 or newer; on older versions, drop it.
- **Biggest files first:** set3 and set4 run first, together. If fix 1 doesn't bring their peak well under about 130 GB each, start with `max_workers=1` for those two and use 2 workers for the rest.

## What to do with the current run
I left it running. The two jobs now running will probably finish. Things get risky once both 12.7 GB files are loaded together. My recommendation:
1. Let the current two files finish and save. With fix 2 they will be skipped on the restart.
2. Then stop the run (`kill 1643744`, the parent process), apply fixes 1 and 2, and restart.

To watch memory while it runs: `watch -n 10 'ps -eo rss,cmd | grep SSBB | grep -v grep; grep MemAvailable /proc/meminfo'`.

I can apply fixes 1 and 2 to the file if you want; I haven't changed it.