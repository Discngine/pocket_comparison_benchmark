"""Shared helpers of the benchmark_v2 pipeline (paths, structure access, RCSB and UniProt queries)."""
import hashlib
import gzip
import json
import os
import time

import gemmi
import numpy as np
import requests

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CACHE = f"{ROOT}/cache"
STRUCTURES = f"{ROOT}/structures"                           # every mmCIF file the pipeline reads, downloaded from RCSB
os.makedirs(STRUCTURES, exist_ok=True)

RCSB_GRAPHQL = "https://data.rcsb.org/graphql"
RCSB_SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"

# Non-polymer components that are not ligands of interest (solvent, buffers, cryo-protectants, ions, detergents).
ADDITIVES = set("""HOH DOD WAT SO4 PO4 GOL EDO PEG PGE PG4 1PE P6G 2PE PE4 PE5 PE8 P33 15P 12P 7PE MPD MRD DMS ACT ACE ACY FMT
EOH MOH IPA BME DTT TRS MES EPE BTB B3P CIT FLC TLA MLI MLA SIN TAR IMD NH4 NO3 SCN CL BR IOD F NA K MG CA ZN MN FE FE2 CO NI
CU CU1 CD HG SR BA CS RB LI AU PT PB YB SM GD TB LA Y1 XE KR AR UNX UNL UNK OLA OLB OLC PLM MYR STE LMT BOG BNG LDA SDS DAO
C8E CXE HTG NAG MAN BMA FUC GAL GLC BGC FUL SIA NDG XYP XYS A2G SUC TRE GLY ALA BCT CO3 OXY O OH PEO PER AZI CYN CAC ARS SF4
FES CLR CHD Y01 1PG PGO PDO BU3 BUD DIO DOX TBU NHE CPS CHT NH2 SEP TPO PTR MSE CSO KCX OCS CME CSD LLP HEZ 16D POP 2HP
PI DPO SUL OXL MOO WO4 VO4 ALF AF3 BEF MGF D10 D12 C14 OCT HEX UND DD9 MYS TWT LNK PG0 ETE TOE PG5 PG6 XPE P4G P3G P4C""".split())

AA3 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
       "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"}
# heavy atom count of the complete standard residue (without OXT)
NHEAVY = {"A": 5, "R": 11, "N": 8, "D": 8, "C": 6, "Q": 9, "E": 9, "G": 4, "H": 10, "I": 8, "L": 8, "K": 9, "M": 8, "F": 11,
          "P": 7, "S": 6, "T": 7, "W": 14, "Y": 12, "V": 7}


def one(resname):
    return AA3.get(resname, gemmi.find_tabulated_residue(resname).one_letter_code.upper() or "X")


def cif_path(pdb, download=True):
    """Path of the mmCIF of an entry in structures/. A missing entry is downloaded once from RCSB; no other source is
    used, so the files the results depend on are all in the project (checksums: structures/MANIFEST.tsv)."""
    pdb = pdb.lower()
    p = f"{STRUCTURES}/{pdb}.cif.gz"
    if os.path.exists(p) and os.path.getsize(p) > 0:
        return p
    if not download:
        return None
    for attempt in range(3):
        try:
            r = requests.get(f"https://files.rcsb.org/download/{pdb.upper()}.cif.gz", timeout=120)
            if r.status_code == 404:
                return None
            r.raise_for_status()
            with open(p + ".tmp", "wb") as f:
                f.write(r.content)
            os.replace(p + ".tmp", p)
            return p
        except requests.RequestException:
            time.sleep(5 * (attempt + 1))
    return None


def read_structure(pdb, download=True):
    p = cif_path(pdb, download)
    if p is None:
        return None
    doc = gemmi.cif.read(p)
    st = gemmi.make_structure_from_block(doc[0])
    st.setup_entities()
    return st


def post_json(url, payload, tries=5, timeout=180):
    for attempt in range(tries):
        try:
            r = requests.post(url, json=payload, timeout=timeout)
            if r.status_code == 204:
                return {}
            r.raise_for_status()
            return r.json()
        except (requests.RequestException, json.JSONDecodeError):
            time.sleep(10 * (attempt + 1))
    raise RuntimeError(f"request failed: {url}")


def cached(name, fn):
    """JSON disk cache for network results."""
    p = f"{CACHE}/{name}.json.gz"
    if os.path.exists(p):
        with gzip.open(p, "rt") as f:
            return json.load(f)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    val = fn()
    with gzip.open(p + ".tmp", "wt") as f:
        json.dump(val, f)
    os.replace(p + ".tmp", p)
    return val


ENTITY_QUERY = """{ polymer_entities(entity_ids: %s) { rcsb_id
  entity_poly { pdbx_seq_one_letter_code_can rcsb_entity_polymer_type }
  rcsb_polymer_entity_container_identifiers { asym_ids auth_asym_ids uniprot_ids }
  rcsb_entity_source_organism { ncbi_taxonomy_id }
  rcsb_polymer_entity_align { reference_database_name reference_database_accession
     aligned_regions { entity_beg_seq_id length ref_beg_seq_id } }
  entry { rcsb_entry_info { resolution_combined experimental_method deposited_model_count }
          rcsb_accession_info { initial_release_date } } } }"""


def entity_info(ids, chunk=200):
    """RCSB annotations of polymer entities ('1ABC_1'): UniProt accessions (SIFTS), chains, resolution, method."""
    out = {}
    for i in range(0, len(ids), chunk):
        part = ids[i:i + chunk]
        data = post_json(RCSB_GRAPHQL, {"query": ENTITY_QUERY % json.dumps(part)})
        for e in data["data"]["polymer_entities"]:
            out[e["rcsb_id"]] = e
    return out


def kabsch_rmsd(a, b):
    """RMSD after optimal superposition of two (n, 3) arrays."""
    a = a - a.mean(0)
    b = b - b.mean(0)
    u, s, vt = np.linalg.svd(a.T @ b)
    d = np.sign(np.linalg.det(u @ vt))
    e = s[0] + s[1] + d * s[2]
    return float(np.sqrt(max(0.0, (a ** 2).sum() + (b ** 2).sum() - 2 * e) / len(a)))


def get_retry(url, params=None, tries=12, timeout=60):
    """GET with retries; raises after the last failure (a failed request is never turned into a cached result)."""
    for attempt in range(tries):
        try:
            r = requests.get(url, params=params, timeout=timeout)
            if r.status_code == 429:                  # rate limit: wait as asked and try again
                time.sleep(float(r.headers.get("Retry-After") or 30))
                raise requests.RequestException("429")
            r.raise_for_status()
            time.sleep(0.2)
            return r
        except requests.RequestException:
            if attempt == tries - 1:
                raise
            time.sleep(5 * (attempt + 1))


def uniprot_sequence(acc):
    """Sequence of a UniProt entry; '' for an accession that is no longer a current entry."""
    return cached(f"uniprot/sequence/{acc}", lambda: "".join(get_retry(f"https://rest.uniprot.org/uniprotkb/{acc}.fasta").text.split("\n")[1:]))


def current_accessions(acc):
    """[acc] if it is a current UniProt entry, else the entries that list it as secondary accession (merged / demerged)."""
    def get():
        if uniprot_sequence(acc):
            return [acc]
        r = get_retry("https://rest.uniprot.org/uniprotkb/search", params={"query": f"sec_acc:{acc}", "fields": "accession", "format": "json", "size": 50})
        return sorted(x["primaryAccession"] for x in r.json()["results"])
    return cached(f"uniprot/current_accession/{acc}", get)


def entity_info_cached(name, ids):
    """entity_info with a disk cache that is completed and written back when ids are missing from it."""
    p = f"{CACHE}/{name}.json.gz"
    info = {}
    if os.path.exists(p):
        with gzip.open(p, "rt") as f:
            info = json.load(f)
    missing = sorted(set(ids) - set(info))
    if missing:
        info.update(entity_info(missing))
        os.makedirs(os.path.dirname(p), exist_ok=True)
        with gzip.open(p + ".tmp", "wt") as f:
            json.dump(info, f)
        os.replace(p + ".tmp", p)
    return info


METHODS, MAX_RES = ("X-ray", "EM", "Neutron"), 3.5          # quality rule of an entry


def quality_ok(method, resolution):
    """X-ray, EM or neutron structure (one method) with resolution <= 3.5 A."""
    try:
        return method in METHODS and float(resolution) <= MAX_RES
    except (TypeError, ValueError):
        return False


def read_tsv(path, text=(), sep="\t"):
    """Table with the columns `text` read as they are written (a chain or component named 'NA' stays 'NA');
    in the other columns an empty field is a missing value."""
    import pandas as pd
    cols = pd.read_csv(path, sep=sep, nrows=0).columns
    return pd.read_csv(path, sep=sep, dtype={c: str for c in text if c in cols}, keep_default_na=False,
                       na_values={c: [""] for c in cols if c not in text})


COMPONENTS_URL = "https://files.wwpdb.org/pub/pdb/data/monomers/components.cif.gz"


def component_inchikeys():
    """{PDB component code: InChIKey} from the wwPDB chemical component dictionary (components.cif.gz, downloaded once
    to cache/wwpdb/; its sha256 is written next to it)."""
    d = f"{CACHE}/wwpdb"
    os.makedirs(d, exist_ok=True)
    src, out = f"{d}/components.cif.gz", f"{d}/comp_inchikey.json.gz"
    if not os.path.exists(out):
        if not os.path.exists(src):
            r = get_retry(COMPONENTS_URL, timeout=600)
            with open(src + ".tmp", "wb") as f:
                f.write(r.content)
            os.replace(src + ".tmp", src)
            with open(src + ".sha256", "w") as f:
                f.write(sha256_file(src) + "\n")
        keys = {}
        for block in gemmi.cif.read(src):
            for row in block.find("_pdbx_chem_comp_descriptor.", ["type", "descriptor"]):
                if row[0] == "InChIKey":
                    keys[block.name] = gemmi.cif.as_string(row[1])
        with gzip.open(out + ".tmp", "wt") as f:
            json.dump(keys, f, sort_keys=True)
        os.replace(out + ".tmp", out)
    with gzip.open(out, "rt") as f:
        return json.load(f)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def structure_manifest():
    """structures/MANIFEST.tsv: every mmCIF file with its sha256, size, download time and latest revision in the file."""
    rows = []
    for fn in sorted(os.listdir(STRUCTURES)):
        if not fn.endswith(".cif.gz"):
            continue
        p = f"{STRUCTURES}/{fn}"
        rev = gemmi.cif.read(p).sole_block().find("_pdbx_audit_revision_history.", ["major_revision", "minor_revision", "revision_date"])
        last = max(((int(r[0]), int(r[1]), r[2]) for r in rev), default=(0, 0, ""))
        rows.append((fn[:4].upper(), sha256_file(p), os.path.getsize(p), time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(os.path.getmtime(p))), f"{last[0]}.{last[1]}", last[2]))
    with open(f"{STRUCTURES}/MANIFEST.tsv", "w") as f:
        f.write("pdb\tsha256\tbytes\tdownloaded_utc\trevision\trevision_date\n")
        f.writelines("\t".join(map(str, r)) + "\n" for r in rows)
    return len(rows)


def align_map(qseq, sseq):
    """Local alignment (Smith-Waterman, BLOSUM62, gap 11/1) of two sequences.

    Returns (mapping, identity, q_span): mapping {query position: (subject position, subject residue)} (1-based) for
    the aligned columns, identity over the aligned columns, and the (first, last) aligned query positions."""
    import parasail
    r = parasail.sw_trace_striped_16(qseq, sseq, 11, 1, parasail.blosum62)
    tq, ts = r.traceback.query, r.traceback.ref
    # start of the local alignment, from its end (end_query / end_ref are 0-based, inclusive)
    qi = r.end_query + 1 - (len(tq) - tq.count("-")) + 1
    si = r.end_ref + 1 - (len(ts) - ts.count("-")) + 1
    m = {}
    same = cols = 0
    first = last = None
    for a, b in zip(tq, ts):
        if a != "-" and b != "-":
            m[qi] = (si, b)
            cols += 1
            same += a == b
            first = first or qi
            last = qi
        if a != "-":
            qi += 1
        if b != "-":
            si += 1
    return m, (same / cols if cols else 0.0), (first, last)


CONTACT = 4.5          # A, ligand heavy atom - residue heavy atom
MIN_LIG_ATOMS = 6


def ligands_of(model, st):
    """Ligand groups of a model: non-polymer residues (not additives, >= 6 heavy atoms) and peptides (<= 20 aa)."""
    out = []
    for chain in model:
        for sub in chain.subchains():
            ent = st.get_entity_of(sub)
            if ent is None:
                continue
            if ent.entity_type == gemmi.EntityType.NonPolymer or ent.entity_type == gemmi.EntityType.Branched:
                for res in sub:
                    if res.name in ADDITIVES:
                        continue
                    atoms = [a for a in res if a.element.atomic_number > 1]
                    if len(atoms) >= MIN_LIG_ATOMS:
                        out.append((f"{res.name}:{chain.name}:{res.seqid.num}", res.name, np.array([a.pos.tolist() for a in atoms])))
            elif ent.entity_type == gemmi.EntityType.Polymer and 2 <= len(ent.full_sequence) <= 20:
                atoms = [a for res in sub for a in res if a.element.atomic_number > 1]
                if len(atoms) >= MIN_LIG_ATOMS:
                    out.append((f"PEPTIDE:{chain.name}:{sub.subchain_id()}", "PEPTIDE", np.array([a.pos.tolist() for a in atoms])))
    return out


def residue_atoms(res):
    return np.array([a.pos.tolist() for a in res if a.element.atomic_number > 1])


def min_dist(a, b):
    return float(np.sqrt(((a[:, None, :] - b[None, :, :]) ** 2).sum(-1)).min())


def uniprot_name(acc):
    """(gene, protein name, organism) of a UniProt accession."""
    def get():
        r = get_retry(f"https://rest.uniprot.org/uniprotkb/search?query=accession:{acc}&fields=gene_primary,protein_name,organism_name&format=tsv")
        f = r.text.strip().split("\n")[1].split("\t")
        return [f[0], f[1].split(" (")[0], f[2].split(" (")[0]]
    return cached(f"uniprot/name/{acc}", get)
