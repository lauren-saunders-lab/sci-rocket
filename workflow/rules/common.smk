import re
import sys

sys.path.append(f"{workflow.basedir}/scripts/demultiplexing")
import preprocess

# Validate that config is valid according to the schema
snakemake.utils.validate(config, schema=f"{workflow.basedir}/schemas/config.schema.yaml")

# Validate that all paths in config exist and are files/directories as expected.
preprocess.validate_config_paths(config)

# Extract unique samples and perform sanity checks on sample sheet and barcodes
samples_unique = preprocess.get_samples(config)

# Extract optional haplotyping samples (Mus musculus)
samples_unique_haplotyping = preprocess.get_haplotyping_samples(samples_unique)

# Constrain wildcard values to resolve downstream mixtures.
wildcard_constraints:
    **preprocess.get_wildcard_constraints(samples_unique, ["sequencing_name", "experiment_name", "sample_name"]),
    **preprocess.get_wildcard_constraints(samples_unique_haplotyping, ["strain1", "strain2"]),
    # Restrict species to the configured names so that paths like
    # "{sample_name}_{species}_..." cannot be mis-split when one sample name
    # is a prefix of another (e.g. "s1" and "s1_SP1" would yield species "SP1_medaka").
    species="|".join(re.escape(s) for s in config["species"]),

# Output path helper.
dir_output = config["dir_output"].rstrip("/")
def out(p: str) -> str:
    return f"{dir_output}/{p.lstrip('/')}"
