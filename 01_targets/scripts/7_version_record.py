"""Version record of the reference set: what it is and what it was made from.

Output: 01_targets/reference_set.VERSION.txt   version, date, sha256 of reference_set.tsv, fpocket image, ChEMBL release,
                                            sha256 of the ligand dictionary, of the structure manifest and of each script
        structures/MANIFEST.tsv             every mmCIF file read (sha256, download time, revision)
Usage: .pixi/envs/default/bin/python 01_targets/scripts/7_version_record.py <version>
"""
import glob
import gzip
import json
import os
import sys
import time

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "shared_code"))   # shared code
from common import CACHE, ROOT, STRUCTURES, sha256_file, structure_manifest  # noqa: E402
from fpocket_local import IMAGE  # noqa: E402


def main():
    version = sys.argv[1]
    n_cif = structure_manifest()
    ref = f"{ROOT}/01_targets/reference_set.tsv"
    status = json.load(gzip.open(f"{CACHE}/chembl/drug_mechanisms/status.json.gz", "rt"))
    lines = [("version", version), ("written_utc", time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())),
             ("reference_set.tsv sha256", sha256_file(ref)), ("targets", sum(1 for _ in open(ref)) - 1),
             ("fpocket image", IMAGE), ("fpocket command", "fpocket -f <entry>.cif -r <number>:<code>:<chain> -d -w cif -l 1"),
             ("ChEMBL release", f"{status.get('chembl_db_version')} ({status.get('chembl_release_date')})"),
             ("ChEMBL downloads (mechanisms, targets, molecules)", "; ".join(f"{n} {time.strftime('%Y-%m-%d', time.gmtime(os.path.getmtime(f'{CACHE}/chembl/drug_mechanisms/{n}.json.gz')))} sha256 {sha256_file(f'{CACHE}/chembl/drug_mechanisms/{n}.json.gz')[:16]}" for n in ("mechanisms", "targets", "molecules"))),
             ("wwPDB components.cif.gz sha256", sha256_file(f"{CACHE}/wwpdb/components.cif.gz")),
             ("structure files", f"{n_cif} in structures/, downloaded from files.rcsb.org"),
             ("structures/MANIFEST.tsv sha256", sha256_file(f"{STRUCTURES}/MANIFEST.tsv")),
             ("inputs/dude_targets.tsv sha256", sha256_file(f"{ROOT}/inputs/dude_targets.tsv"))]
    for p in sorted(glob.glob(f"{ROOT}/01_targets/scripts/*.py")) + [f"{ROOT}/shared_code/common.py", f"{ROOT}/shared_code/fpocket_local.py", f"{ROOT}/01_targets/run.sh"]:
        lines.append((os.path.relpath(p, ROOT) + " sha256", sha256_file(p)))
    for p in sorted(glob.glob(f"{ROOT}/01_targets/intermediate/*")):
        lines.append((os.path.relpath(p, ROOT) + " sha256", sha256_file(p)))
    with open(f"{ROOT}/01_targets/reference_set.VERSION.txt", "w") as f:
        f.writelines(f"{k}: {v}\n" for k, v in lines)
    print(open(f"{ROOT}/01_targets/reference_set.VERSION.txt").read())


if __name__ == "__main__":
    main()
