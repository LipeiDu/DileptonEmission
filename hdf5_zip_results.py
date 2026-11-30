"""Pack completed dilepton results into HDF5 before removing the text files."""

import argparse
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import h5py
import numpy as np


def zip_spvn_results_into_hdf5(final_results_folder, event_id):
    results = Path(final_results_folder)
    if not event_id or Path(event_id).name != event_id or event_id in {".", ".."}:
        raise ValueError("event ID must be a single filename component")

    inclusive = sorted(p for p in results.glob("Total_dilepton_*.dat") if p.is_file())
    if not inclusive:
        print(f"No Total_dilepton_*.dat files in {results}", file=sys.stderr)
        return False
    decomposition = sorted(p for p in results.glob("QGP_*.dat") if p.is_file())
    tables = inclusive + decomposition

    name = f"dilepton_results_{event_id}"
    archive = results / f"{name}.h5"
    # Write on the same filesystem so the final rename is atomic. A failed
    # conversion leaves both the originals and any previous archive in place.
    with TemporaryDirectory(prefix=".dilepton-pack-", dir=results) as tmp:
        pending = Path(tmp) / archive.name
        with h5py.File(pending, "w") as h5:
            group = h5.create_group(name)
            for table in tables:
                with table.open("r", encoding="utf-8") as stream:
                    header = stream.readline()
                    stream.seek(0)
                    try:
                        data = np.loadtxt(stream, ndmin=1)
                    except ValueError as error:
                        raise ValueError(f"{table}: {error}") from error
                if data.size == 0:
                    raise ValueError(f"{table}: no numeric data")
                dataset = group.create_dataset(
                    table.name, data=data, compression="gzip", compression_opts=9
                )
                if header.startswith("#"):
                    dataset.attrs["header"] = np.bytes_(header.encode("utf-8"))
        pending.replace(archive)

    for table in tables:
        table.unlink()
    print(f"Packed {len(tables)} tables into {archive}")
    return True


def main(event_id):
    try:
        return 0 if zip_spvn_results_into_hdf5("results", event_id) else 1
    except (OSError, ValueError) as error:
        print(f"Result packing failed: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("event_id", help="identifier used in the archive filename")
    sys.exit(main(parser.parse_args().event_id))
