"""Prepare Guillen and Venturelli tables from the current ChEBI report."""
from pathlib import Path
import logging
from time import perf_counter
import pandas as pd
import reframed

logger = logging.getLogger(__name__)

ROOT = Path(__file__).resolve().parents[2]
REFERENCE_PATH = ROOT / "data/generated/chebi_compound_class/met_chebi_class.tsv"
MODEL_DIR = ROOT / "models/Venturelli2018/species_used_noO2"
CLASS_COLUMN = "self defined super class"
# Optional display changes, e.g. {"amino acids & deriv.": "amino acids"}.
# By default both studies keep the report labels exactly as written.
CLASS_LABELS = {}


def rename_class_labels(table):
    """Return a copy with display labels changed, preserving all other data."""
    result = table.copy()
    result[CLASS_COLUMN] = result[CLASS_COLUMN].replace(CLASS_LABELS)
    changed = table[CLASS_COLUMN].ne(result[CLASS_COLUMN]).sum()
    logger.info("Updated superclass labels for %d metabolites", changed)
    return result


def load_venturelli_models(model_dir=MODEL_DIR):
    paths = sorted(Path(model_dir).glob("*.xml"))
    if not paths:
        raise FileNotFoundError(f"No Venturelli models found in {model_dir}")
    logger.info("Loading %d Venturelli models from %s", len(paths), model_dir)
    models = {}
    for number, path in enumerate(paths, 1):
        logger.info("Loading model %d/%d: %s", number, len(paths), path.stem)
        models[path.stem] = reframed.load_cbmodel(
            str(path), exchange_detection="R_EX_(?!biomass__40__e__41__)"
        )
    return models


def agora_to_bigg(models=None):
    """Map AGORA IDs to bare BiGG IDs. Keep unmapped metabolites as None."""
    if models is None:
        models = load_venturelli_models()

    mapping = {}

    # loop through models
    for model in models.values():
        for agora_id in model.get_external_metabolites():

            mapping.setdefault(agora_id, None)
            metadata = model.metabolites[agora_id].metadata
            for bigg_id in metadata.get("bigg.metabolite") or []:

                if not bigg_id or bigg_id == "NaN":
                    continue
                if mapping[agora_id] not in (None, bigg_id):
                    raise ValueError(f"Conflicting BiGG IDs for {agora_id}")
                mapping[agora_id] = bigg_id
    return mapping


def prepare_venturelli_classes(reference, models=None):
    """Copy report rows by BiGG ID, preserving every external AGORA ID."""

    mapping = agora_to_bigg(models)

    # The report uses full extracellular IDs, e.g. M_glc__D_e.
    keys = [f"M_{key}_e" if key else None for key in mapping.values()]

    table = reference.reindex(keys)
    table.index = pd.Index(mapping.keys(), name="agora_id")

    missing = ~pd.Index(keys).isin(reference.index)
    table.loc[missing, :] = ""
    table.loc[missing, CLASS_COLUMN] = "other"
    logger.info("Matched %d of %d AGORA metabolites to report rows", sum(~missing), len(table))
    return rename_class_labels(table).sort_index()


def prepare_guillen_classes(reference):
    """Retain all rows currently used by the Guillen notebook."""
    return rename_class_labels(reference)


def main(reference_path=REFERENCE_PATH, output_dir=ROOT / "data"):
    """Write both generated tables and log progress"""
    logging.basicConfig(level=logging.INFO, format="[%(levelname)s] %(message)s")
    
    logger.setLevel(logging.INFO)
    
    started = perf_counter()
    
    logger.info("Reading classification report: %s", reference_path)
    reference = pd.read_csv(reference_path, sep="\t", index_col=0, dtype=str, keep_default_na=False)
    
    legacy = ["chebi id", "chebi class", CLASS_COLUMN]
    current = ["chebi id", "chebi id source", "chebi class", "chebi class source", CLASS_COLUMN]
    if reference.index.name != "bigg id" or list(reference) not in (legacy, current):
        raise ValueError("Expected the four- or six-column ChEBI classification report")
    
    if not reference.index.is_unique or not reference.index.str.fullmatch(r"M_.+_e").all():
        raise ValueError("Expected unique extracellular BiGG IDs in the report")
    
    logger.info("Reference: %d metabolites across %d superclass labels",
                len(reference), reference[CLASS_COLUMN].nunique())
    
    for study, prepare in (
        ("Venturelli2018", prepare_venturelli_classes),
        ("Guillen2021", prepare_guillen_classes),
    ):
        logger.info("Preparing %s classifications", study)
        table = prepare(reference)
        logger.info("%s: %d metabolites, %d classes, %d other",
                    study, len(table), table[CLASS_COLUMN].nunique(),
                    table[CLASS_COLUMN].eq("other").sum())
        
        path = Path(output_dir) / study / "generated/met_chebi_class.tsv"
        path.parent.mkdir(parents=True, exist_ok=True)
        table.to_csv(path, sep="\t")
        logger.info("Saved %s", path)
    logger.info("Finished preparing both case studies in %.1f seconds", perf_counter() - started)


if __name__ == "__main__":
    main()
