rule download_varlociraptor:
    output:
        binary="resources/tools/conversion_comp/varlociraptor/target/release/varlociraptor",
    log:
        "logs/conversion_benchmark/download_varlociraptor.log",
    params:
        repo="https://github.com/varlociraptor/varlociraptor.git",
        ref=config["conversion_benchmark"]["varlociraptor_branch"],
        checkout_dir="resources/tools/conversion_comp/varlociraptor",
    conda:
        "../envs/rust.yaml"
    resources:
        mem_mb=16000,
    shell:
        r"""
        (
            # conda-forge's c-compiler v2 no longer exports AR, and it ships the
            # binutils only triple-prefixed on PATH. jemalloc-sys' configure then
            # falls back to AR=":", builds no libjemalloc.a and dies in
            # install_lib_static, so point it at conda's binutils explicitly.
            if ! command -v ar > /dev/null; then
                export AR="$CONDA_PREFIX/x86_64-conda-linux-gnu/bin/ar"
                export RANLIB="$CONDA_PREFIX/x86_64-conda-linux-gnu/bin/ranlib"
                export NM="$CONDA_PREFIX/x86_64-conda-linux-gnu/bin/nm"
            fi

            rm -rf {params.checkout_dir}
            mkdir -p $(dirname {params.checkout_dir})
            git clone {params.repo} {params.checkout_dir}
            cd {params.checkout_dir}
            git checkout {params.ref}
            cargo build --release
        ) > {log} 2>&1

        # params.checkout_dir is a plain local path, but output.binary goes
        # through the storage provider and resolves under .snakemake/storage/.
        # Copy the artifact over, like bsmapz_clone_and_build does.
        mkdir -p $(dirname {output.binary})
        cp {params.checkout_dir}/target/release/varlociraptor {output.binary}
        """


# candidates with variant:    https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/latest/GRCh38/
rule download_untreated_fastq:
    output:
        "resources/Illumina_pe/untreated/dummy/dummy_{read}.fastq.gz",
    log:
        "logs/conversion_benchmark/download_untreated_fastq_{read}.log",
    params:
        url=lambda wc: config["conversion_benchmark"]["untreated_fastq_urls"][f"R{wc.read}"],
    conda:
        "../envs/shell_cmds.yaml"
    retries: 3
    wildcard_constraints:
        read="1|2",
    shell:
        """
            curl -fSL -C - --retry 5 --retry-all-errors \
            -o {output} {params.url} \
        """



rule download_variant_truth:
    output:
        "resources/conversion/candidates_variants.vcf.gz",
    log:
        "logs/conversion_benchmark/download_variant_truth.log",
    params:
        url=config["conversion_benchmark"]["truth_url"],
    conda:
        "../envs/shell_cmds.yaml"
    retries: 3
    shell:
        "curl -fsSL --retry 5 --retry-all-errors -o {output} {params.url} 2> {log}"


rule index_variant_truth:
    input:
        "resources/conversion/candidates_variants.vcf.gz",
    output:
        "resources/conversion/candidates_variants.vcf.gz.csi",
    log:
        "logs/conversion_benchmark/index_variant_truth.log",
    conda:
        "../envs/samtools.yaml"
    shell:
        "bcftools index -f {input} 2> {log}"


rule variants_focus_chromosome:
    input:
        vcf="resources/conversion/candidates_variants.vcf.gz",
        idx="resources/conversion/candidates_variants.vcf.gz.csi",
    output:
        bcf="resources/conversion/variants_focus_chromosome.bcf",
        csi="resources/conversion/variants_focus_chromosome.bcf.csi",
    threads: 4
    conda:
        "../envs/samtools.yaml"
    log:
        "logs/conversion_benchmark/variants_focus_chromosome.log",
    params:
        region=f"chr{str(config["conversion_benchmark"]["chromosome"])}",
    shell:
        r"""
        (
            set -euo pipefail
            bcftools view --regions {params.region} --threads {threads} \
                -Ob -o {output.bcf} {input.vcf}
            bcftools index -f {output.bcf}
        ) 2> {log}
        """

# Change the chromosome from chr21 to 21
rule rename_variant_chromosome:
    input:
        "resources/conversion/variants_focus_chromosome.bcf",
    output:
        "resources/conversion/candidates_variants_renamed.bcf",
    log:
        "logs/conversion_benchmark/rename_variant_chromosome.log",
    threads: 4
    conda:
        "../envs/samtools.yaml"
    params:
        chrom=str(config["conversion_benchmark"]["chromosome"]),
    shell:
        r"""
        (
            set -euo pipefail
            printf 'chr%s\t%s\n' "{params.chrom}" "{params.chrom}" > {output}.chrmap
            bcftools annotate --threads {threads} --rename-chrs {output}.chrmap \
                -Ob -o {output} {input}
            rm -f {output}.chrmap
        ) 2> {log}
        """


# Random C/G positions without a known variant (true negatives), CpG and non-CpG, to measure false positives
rule sample_negative_candidates:
    input:
        fasta=f"resources/{str(config["conversion_benchmark"]["chromosome"])}.fasta",
        fai=f"resources/{str(config["conversion_benchmark"]["chromosome"])}.fasta.fai",
        truth="resources/conversion/candidates_variants_renamed.bcf",
    output:
        "resources/conversion/negative_candidates.bcf",
    log:
        "logs/conversion_benchmark/sample_negative_candidates.log",
    conda:
        "../envs/python.yaml"
    params:
        chromosome=str(config["conversion_benchmark"]["chromosome"]),
        per_group=config["conversion_benchmark"]["negatives"]["per_group"],
        seed=config["conversion_benchmark"]["negatives"]["seed"],
    script:
        "../scripts/sample_negative_candidates.py"


rule split_conversion_candidates:
    input:
        "resources/conversion/candidates_variants_renamed.bcf",
    output:
        scatter.split_candidates("resources/conversion/candidates_{scatteritem}.bcf"),
    log:
        "logs/conversion_benchmark/split_conversion_candidates.log",
    conda:
        "../envs/rbt.yaml"
    shell:
        "rbt vcf-split {input} {output} 2> {log}"


# Slice the alignment to the *variant* candidate regions of this scatter item.
# `resources/conversion/candidates_{scatteritem}.bed` is produced by the generic
# `scatter_candidates_to_bed` rule (alignments.smk).
rule conversion_scatter_aligned_reads:
    input:
        alignment="resources/Illumina_pe/{sample}/alignment_focused_downsampled_dedup_renamed.bam",
        index="resources/Illumina_pe/{sample}/alignment_focused_downsampled_dedup_renamed.bam.bai",
        candidate="resources/conversion/candidates_{scatteritem}.bed",
    output:
        "resources/Illumina_pe/conversion/{sample}/alignment_{scatteritem}.bam",
    log:
        "logs/conversion_benchmark/scatter_aligned_reads/{sample}_{scatteritem}.log",
    conda:
        "../envs/samtools.yaml"
    shell:
        r"""
        (
            set -euo pipefail
            samtools view -b -L {input.candidate} {input.alignment} > {output}
            # varlociraptor needs at least one read; fall back to the last record on empty slices.
            if [ "$(samtools view -c {output})" -eq 0 ]; then
                samtools view -H {input.alignment} > {output}.tmp.sam
                samtools view {input.alignment} | tail -n 1 >> {output}.tmp.sam
                samtools view -b {output}.tmp.sam > {output}
                rm -f {output}.tmp.sam
            fi
        ) 2> {log}
        """


rule conversion_scatter_aligned_reads_index:
    input:
        "resources/Illumina_pe/conversion/{sample}/alignment_{scatteritem}.bam",
    output:
        "resources/Illumina_pe/conversion/{sample}/alignment_{scatteritem}.bam.bai",
    log:
        "logs/conversion_benchmark/scatter_aligned_reads_index/{sample}_{scatteritem}.log",
    conda:
        "../envs/samtools.yaml"
    shell:
        "samtools index {input} 2> {log}"


rule varlociraptor_conversion_preprocess:
    input:
        varlo="resources/tools/conversion_comp/varlociraptor/target/release/varlociraptor",
        chromosome=f"resources/{str(config["conversion_benchmark"]["chromosome"])}.fasta",
        genome_index=f"resources/{str(config["conversion_benchmark"]["chromosome"])}.fasta.fai",
        alignments="resources/Illumina_pe/conversion/{sample}/alignment_{scatteritem}.bam",
        alignment_index="resources/Illumina_pe/conversion/{sample}/alignment_{scatteritem}.bam.bai",
        candidates="resources/conversion/candidates_{scatteritem}.bcf",
    output:
        "results/conversion_benchmark/preprocessed/Illumina_pe/{sample}/normal_{scatteritem}.bcf",
    log:
        "logs/conversion_benchmark/preprocess/{sample}_{scatteritem}.log",
    benchmark:
        "benchmarks/conversion_benchmark/preprocess/{sample}_{scatteritem}.txt"
    conda:
        "../envs/rust.yaml"
    resources:
        mem_mb=16000,
    params:
        # untreated WGS has no base conversion; EM-seq / MethylSeq convert
        # unmethylated C -> T (read as T).
        # base_conversion=lambda wc: (
            # "" if wc.sample == "untreated" else "--base-conversion C:T"
        # ),
        base_conversion="",
        # base_conversion="--base-conversion C:T",
    shell:
        """
        chmod +x {input.varlo}
        {input.varlo} preprocess variants --omit-mapq-adjustment --max-depth 5000 \
        {input.chromosome} --candidates {input.candidates} --bam {input.alignments} \
        {params.base_conversion} > {output} 2> {log}
        """


rule varlociraptor_conversion_call_single:
    input:
        varlo="resources/tools/conversion_comp/varlociraptor/target/release/varlociraptor",
        obs="results/conversion_benchmark/preprocessed/Illumina_pe/{sample}/normal_{scatteritem}.bcf",
        scenario=workflow.source_path("../scenarios/scenario_conversion_single.yaml"),
    output:
        "results/conversion_benchmark/Illumina_pe/called/{sample}/calls_{scatteritem}.bcf",
    log:
        "logs/conversion_benchmark/call_single/{sample}_{scatteritem}.log",
    benchmark:
        "benchmarks/conversion_benchmark/call_single/{sample}_{scatteritem}.txt"
    wildcard_constraints:
        # exclude the aggregate output dir of the joint call
        sample=r"(?!conversion_multi_all)[^/]+",
    conda:
        "../envs/rust.yaml"
    shell:
        """
            chmod +x {input.varlo}
            {input.varlo} call variants generic --scenario {input.scenario} --obs normal={input.obs} > {output} 2> {log}
        """


rule varlociraptor_conversion_call_multi:
    input:
        varlo="resources/tools/conversion_comp/varlociraptor/target/release/varlociraptor",
        emseq="results/conversion_benchmark/preprocessed/Illumina_pe/EMSeq_HG002_LAB01_REP01/normal_{scatteritem}.bcf",
        methylseq="results/conversion_benchmark/preprocessed/Illumina_pe/MethylSeq_HG002_LAB01_REP01/normal_{scatteritem}.bcf",
        untreated="results/conversion_benchmark/preprocessed/Illumina_pe/untreated/normal_{scatteritem}.bcf",
        scenario=workflow.source_path("../scenarios/scenario_conversion_all.yaml"),
    output:
        "results/conversion_benchmark/Illumina_pe/called/conversion_multi_all/calls_{scatteritem}.bcf",
    log:
        "logs/conversion_benchmark/call_multi/{scatteritem}.log",
    benchmark:
        "benchmarks/conversion_benchmark/call_multi/{scatteritem}.txt"
    conda:
        "../envs/rust.yaml"
    shell:
        """
            chmod +x {input.varlo}
            {input.varlo} call variants generic --scenario {input.scenario} --obs emseq={input.emseq} methylseq={input.methylseq} untreated={input.untreated} > {output} 2> {log}
        """


# The per-scatter `calls_*.bcf` are turned into a single `varlo.bed` (concatenated
# VCF) by the generic `bcf_to_vcf` + `gather_calls` rules (call_type ==
# "conversion_benchmark"). `event_probs_df` then applies FDR control and writes a
# tidy per-site table.
rule conversion_event_probs_df:
    input:
        calls="results/conversion_benchmark/Illumina_pe/called/{sample}/result_files/varlo.bed",
        cg_candidates="resources/21/candidates.bcf",
    output:
        "results/conversion_benchmark/Illumina_pe/called/{sample}/result_files/events_{fdr}.parquet",
        "results/conversion_benchmark/Illumina_pe/called/{sample}/result_files/events_{fdr}.csv",
    log:
        "logs/conversion_benchmark/event_probs_df/{sample}_{fdr}.log",
    conda:
        "../envs/python.yaml"
    resources:
        mem_mb=4000,
    params:
        alpha=lambda wc: float(wc.fdr),
    script:
        "../scripts/event_probs_df.py"


rule plot_conversion_probs:
    input:
        multi="results/conversion_benchmark/Illumina_pe/called/conversion_multi_all/result_files/events_{fdr}.parquet",
        multi_with="results/conversion_benchmark/Illumina_pe/called/conversion_multi_all_with/result_files/events_{fdr}.parquet",
        emseq="results/conversion_benchmark/Illumina_pe/called/EMSeq_HG002_LAB01_REP01/result_files/events_{fdr}.parquet",
        emseq_with="results/conversion_benchmark/Illumina_pe/called/EMSeq_HG002_LAB01_REP01_with/result_files/events_{fdr}.parquet",
        methylseq="results/conversion_benchmark/Illumina_pe/called/MethylSeq_HG002_LAB01_REP01/result_files/events_{fdr}.parquet",
        methylseq_with="results/conversion_benchmark/Illumina_pe/called/MethylSeq_HG002_LAB01_REP01_with/result_files/events_{fdr}.parquet",
        untreated="results/conversion_benchmark/Illumina_pe/called/untreated/result_files/events_{fdr}.parquet",
        untreated_with="results/conversion_benchmark/Illumina_pe/called/untreated_with/result_files/events_{fdr}.parquet",
    output:
        "results/conversion_benchmark/Illumina_pe/plots/conversion_probs_{fdr}.html",
    log:
        "logs/conversion_benchmark/plot_conversion_probs_{fdr}.log",
    conda:
        "../envs/python.yaml"
    resources:
        mem_mb=4000,
    params:
        alpha=lambda wc: float(wc.fdr),
    script:
        "../scripts/plot_conversion_probs.py"
