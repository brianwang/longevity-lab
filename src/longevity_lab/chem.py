"""Resolve compound identifiers to SMILES and compute RDKit descriptors."""

from __future__ import annotations

import json
import time
from pathlib import Path

import requests
from rdkit import Chem
from rdkit.Chem import Descriptors, QED, rdFingerprintGenerator

CACHE_PATH = Path("data/cache/cas_smiles.json")
PUBCHEM = (
    "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/"
    "{}/property/CanonicalSMILES/TXT"
)
HEADERS = {"User-Agent": "longevity-lab/0.1 (open research project)"}

# Curated, mostly size-independent descriptors. Full RDKit descriptor lists are
# large and highly collinear, which hurts small tabular datasets.
DESCRIPTORS = {
    "MolWt": Descriptors.MolWt,
    "MolLogP": Descriptors.MolLogP,
    "TPSA": Descriptors.TPSA,
    "NumHDonors": Descriptors.NumHDonors,
    "NumHAcceptors": Descriptors.NumHAcceptors,
    "NumRotatableBonds": Descriptors.NumRotatableBonds,
    "RingCount": Descriptors.RingCount,
    "NumAromaticRings": Descriptors.NumAromaticRings,
    "NumAliphaticRings": Descriptors.NumAliphaticRings,
    "FractionCSP3": Descriptors.FractionCSP3,
    "HeavyAtomCount": Descriptors.HeavyAtomCount,
    "NumHeteroatoms": Descriptors.NumHeteroatoms,
    "NOCount": Descriptors.NOCount,
    "NHOHCount": Descriptors.NHOHCount,
    "NumRadicalElectrons": Descriptors.NumRadicalElectrons,
    "LabuteASA": Descriptors.LabuteASA,
    "BertzCT": Descriptors.BertzCT,
    "BalabanJ": Descriptors.BalabanJ,
    "HallKierAlpha": Descriptors.HallKierAlpha,
    "Kappa1": Descriptors.Kappa1,
    "Kappa2": Descriptors.Kappa2,
    "Kappa3": Descriptors.Kappa3,
    "Chi0": Descriptors.Chi0,
    "Chi1": Descriptors.Chi1,
    "MaxPartialCharge": Descriptors.MaxPartialCharge,
    "MinPartialCharge": Descriptors.MinPartialCharge,
    "NumValenceElectrons": Descriptors.NumValenceElectrons,
}
FEATURE_NAMES = [*DESCRIPTORS, "QED"]

FP_BITS = 2048
FP_NAMES = [f"morgan_{i}" for i in range(FP_BITS)]
_MORGAN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=FP_BITS)


def load_cache(path: Path = CACHE_PATH) -> dict:
    if path.exists():
        return json.loads(path.read_text())
    return {}


def save_cache(cache: dict, path: Path = CACHE_PATH) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(cache, indent=0, sort_keys=True))


class _Transient(Exception):
    """PubChem was rate-limiting or unavailable; do not cache this miss."""


def _pubchem(identifier: str, session: requests.Session, timeout: int = 20):
    url = PUBCHEM.format(requests.utils.quote(str(identifier), safe=""))
    for attempt in range(3):
        try:
            r = session.get(url, timeout=timeout)
        except requests.RequestException:
            time.sleep(2**attempt)
            continue
        if r.status_code == 200:
            text = r.text.strip().splitlines()
            if not text:
                return None
            smiles = text[0].strip()
            return smiles if Chem.MolFromSmiles(smiles) is not None else None
        if r.status_code == 404:
            return None
        if r.status_code in (429, 500, 502, 503, 504):
            time.sleep(2**attempt)
            continue
        return None
    raise _Transient(identifier)


def resolve_smiles(
    key: str, cas, name, cache: dict, session: requests.Session | None = None,
    sleep: float = 0.21,
):
    """Look up SMILES by CAS first, then by name. Cached (including real misses)."""
    if key in cache:
        return cache[key]
    owns_session = session is None
    if session is None:
        session = requests.Session()
        session.headers.update(HEADERS)
    smiles = None
    try:
        for identifier in (cas, name):
            if identifier is None or str(identifier).strip().lower() in ("", "nan"):
                continue
            smiles = _pubchem(identifier, session)
            if smiles:
                break
    except _Transient:
        return None  # transient failure: leave uncached so a rerun retries
    finally:
        if owns_session:
            session.close()
    cache[key] = smiles
    time.sleep(sleep)  # stay under PubChem's 5 requests/second
    return smiles


def featurize(smiles: str) -> dict | None:
    """RDKit descriptors for one SMILES, or None if it cannot be parsed."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    row: dict[str, float] = {}
    for name, fn in DESCRIPTORS.items():
        try:
            row[name] = float(fn(mol))
        except Exception:  # noqa: BLE001 - a descriptor may fail on odd molecules
            row[name] = float("nan")
    try:
        row["QED"] = float(QED.qed(mol))
    except Exception:  # noqa: BLE001
        row["QED"] = float("nan")
    return row


def fingerprint(smiles: str) -> dict | None:
    """Morgan (radius 2) bits; 2048 is the standard size for small QSAR sets."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    fp = _MORGAN.GetFingerprintAsNumPy(mol)
    return {name: float(bit) for name, bit in zip(FP_NAMES, fp)}
