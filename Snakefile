import os

# --- Configuration ---
# Path to the text file containing local VCF paths (one per line)
VCF_LIST_FILE = "vcf_list.txt"

# Reference and LiftOver resources
REF = "resources/hg38.fa"
REF_DICT = "resources/hg38.dict"
CHAIN = "resources/hg19ToHg38.over.chain.gz"

# --- Helper Functions ---
def get_vcf_paths(file_list):
    """
    Reads local VCF paths from a text file.
    """
    if not os.path.exists(file_list):
        print(f"Warning: {file_list} not found.")
        return []
    with open(file_list, "r") as f:
        # Filter out empty lines and ensure we only process .vcf.gz files
        return [line.strip() for line in f if line.strip() and line.strip().endswith(".vcf.gz")]

ALL_VCFS = get_vcf_paths(VCF_LIST_FILE)

# Map the filename (without extension) to its full path for rule lookup
# This allows the script to handle VCFs from any directory
VCF_MAP = {os.path.basename(p).replace(".vcf.gz", ""): p for p in ALL_VCFS}

def get_targets():
    targets = []
    for vcf_path in ALL_VCFS:
        filename = os.path.basename(vcf_path)
        base = filename.replace(".vcf.gz", "")
        targets.append(f"remapped/{base}.hg38.vcf.gz")
    return targets

# --- Rules ---
rule all:
    input:
        get_targets()

rule download_hg38:
    output:
        fa = REF,
        dict = REF_DICT
    shell:
        "mkdir -p resources && "
        "curl -L https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz -o resources/hg38.fa.gz && "
        "gunzip resources/hg38.fa.gz && "
        "samtools faidx {output.fa} && "
        "picard CreateSequenceDictionary R={output.fa} O={output.dict}"

rule download_chain:
    output:
        CHAIN
    shell:
        "mkdir -p resources && "
        "curl -L https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz -o {output}"

rule generate_chr_map:
    """
    Creates a chromosome mapping file for bcftools (e.g., 1 -> chr1).
    """
    output:
        temp("intermediates/chr_map.txt")
    shell:
        """
        seq 1 22 > {output}.tmp
        echo -e "X\\nY\\nMT" >> {output}.tmp
        awk '{{print $1" chr"$1}}' {output}.tmp | sed 's/chrMT/chrM/g' > {output}
        rm {output}.tmp
        """

rule pre_picard_preparation:
    """
    Rename chromosomes, normalize, and filter VCFs before running Picard.
    """
    input:
        vcf = lambda wildcards: VCF_MAP[wildcards.filename],
        chr_map = "intermediates/chr_map.txt"
    output:
        vcf = temp("intermediates/{filename}.pre_picard.vcf.gz"),
        tbi = temp("intermediates/{filename}.pre_picard.vcf.gz.tbi")
    shell:
        """
        bcftools annotate --rename-chrs {input.chr_map} {input.vcf} | \
            bcftools norm -m- | \
            bcftools annotate -x INFO | \
            bcftools view -v snps,indels -Oz -o {output.vcf}
        tabix -f -p vcf {output.vcf}
        """

rule picard_liftover:
    """
    Run Picard LiftoverVcf on the prepared VCFs.
    """
    input:
        vcf = "intermediates/{filename}.pre_picard.vcf.gz",
        tbi = "intermediates/{filename}.pre_picard.vcf.gz.tbi",
        ref = REF,
        ref_dict = REF_DICT,
        chain = CHAIN
    output:
        vcf = "remapped/{filename}.hg38.vcf.gz",
        tbi = "remapped/{filename}.hg38.vcf.gz.tbi",
        reject = "remapped/{filename}.picard_rejected.vcf"
    resources:
        mem_mb = 16384
    shell:
        """
        picard -Xmx16g LiftoverVcf \
            I={input.vcf} \
            O={output.vcf} \
            CHAIN={input.chain} \
            REJECT={output.reject} \
            R={input.ref} \
            WRITE_ORIGINAL_POSITION=true \
            MAX_RECORDS_IN_RAM=50000 \
            RECOVER_SWAPPED_REF_ALT=true \
            CREATE_INDEX=true
        """
