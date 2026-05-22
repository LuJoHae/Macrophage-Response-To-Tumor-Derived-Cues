rule get_unibind_TFBS_enrichment_repo:
    """
    Clone the git repository with the UniBind TFBS enrichment tool.
    """
    output:
        repository_cloned_flag_file = touch(os.path.join("src/r", "unibind_repository_cloned_flag_file"))
    params:
        clone_dir = os.path.join("src/r")
    threads: 1
    benchmark:
        os.path.join(config["benchmarks_dir"], "unibind_TFBS_enrichment", "get_repo.txt")
    shell:
        """
        cd {params.clone_dir}
        git clone https://bitbucket.org/CBGR/unibind_enrichment.git
        """

rule get_LOLA_database_for_unibind_enrichment:
    """
    """
    input:
        rules.get_unibind_TFBS_enrichment_repo.output.repository_cloned_flag_file
    output:
        lola_db = os.path.join(config["data_dir"], "unibind_TFBS_enrichment", "hg38_robust_UniBind_LOLA.RDS")
    params:
        zenodo_fetch_script = os.path.join("src/r", "unibind_enrichment", "bin", "zenodo_fetch")
    threads: 1
    log:
        os.path.join(config["logs_dir"], "unibind_TFBS_enrichment", "get_LOLA_db.log")
    benchmark:
        os.path.join(config["benchmarks_dir"], "unibind_TFBS_enrichment", "get_LOLA_db.txt")
    shell:
        """
        wget \
            -O {output.lola_db} \
            https://zenodo.org/api/records/4704641/files/hg38_robust_UniBind_LOLA.RDS/content \
        2> {log}
        """

rule get_chrom_sizes:
    """
    """
    input:
        genome_fasta = rules.get_genome.output.genome_fasta
    output:
        chrom_sizes = os.path.join(config["data_dir"], "genome", "hg38.chromsizes")
    threads: 1
    log:
        os.path.join(config["logs_dir"], "unibind_TFBS_enrichment", "get_chrom_sizes.log")
    benchmark:
        os.path.join(config["benchmarks_dir"], "unibind_TFBS_enrichment", "get_chrom_sizes.txt")
    container:
        "docker://staphb/samtools:1.22.1"
    shell:
        """
        samtools faidx {input.genome_fasta}
        cut -f1,2 {input.genome_fasta}.fai > {output.chrom_sizes} \
        2> {log}
        """

rule prepare_TSS_annotations:
    """
    """
    input:
        raw_TSS_annotations = "raw_TSS_annotations.bed",
        chrom_sizes = rules.get_chrom_sizes.output.chrom_sizes
    output:
        TSS_annotations = os.path.join(config["data_dir"], "unibind_TFBS_enrichment", "TSS_annotations", "mRNA_entrez_annotations_processed_sorted.bed")
    params:
        prepare_TSS_annotations_script = os.path.join("src/r", "prepare_TSS_annotations.sh"),
        output_dir = os.path.join(config["data_dir"], "unibind_TFBS_enrichment", "TSS_annotations")
    threads: 1
    log:
        os.path.join(config["logs_dir"], "unibind_TFBS_enrichment", "prepare_TSS_annotations.log")
    benchmark:
        os.path.join(config["benchmarks_dir"], "unibind_TFBS_enrichment", "prepare_TSS_annotations.txt")
    conda:
        "../envs/downstream.yaml"
    shell:
        """
        bash {params.prepare_TSS_annotations_script} \
            {input.raw_TSS_annotations} \
            {input.chrom_sizes} \
            {params.output_dir} \
        2> {log}
        """

rule prepare_symbol2entrez_mapping:
    """
    """
    input:
        DEGs = os.path.join(config["output_dir"], "downstream_analysis", "DEA", "ADO_vs_M1", "DEA_results.tsv"),
    output:
        mapping = os.path.join(config["data_dir"], "unibind_TFBS_enrichment", "symbol2entrez_mapping.tsv")
    params:
        mapping_script = os.path.join("src/r", "generate_symbol2entrez_mapping.R")
    threads: 1
    log:
        os.path.join(config["logs_dir"], "unibind_TFBS_enrichment", "prepare_symbol_to_entrez_mapping.log")
    benchmark:
        os.path.join(config["benchmarks_dir"], "unibind_TFBS_enrichment", "prepare_symbol_to_entrez_mapping.txt")
    conda:
        "../envs/downstream.yaml"
    shell:
        """
        Rscript {params.mapping_script} \
            -i {input.DEGs} \
            -o {output.mapping} \
        2> {log}
        """

rule generate_background:
    """
    """
    input:
        DEGs = os.path.join(config["output_dir"], "downstream_analysis", "DEA", "ADO_vs_M1", "DEA_results.tsv"),
        TSS_annotations = rules.prepare_TSS_annotations.output.TSS_annotations,
        symbol2entrez_mapping = rules.prepare_symbol2entrez_mapping.output.mapping
    output:
        background_file = os.path.join(config["output_dir"], "unibind_enrichment", "background.bed")
    params:
        output_dir = os.path.join(config["output_dir"], "unibind_enrichment"),
        generate_background_script = os.path.join("src/r", "prepare_background.R")
    threads: 1
    log:
        os.path.join(config["logs_dir"], "unibind_TFBS_enrichment", "generate_background.log")
    benchmark:
        os.path.join(config["benchmarks_dir"], "unibind_TFBS_enrichment", "generate_background.txt")
    conda:
        "../envs/downstream.yaml"
    shell:
        """
        Rscript {params.generate_background_script} \
            -i {input.DEGs} \
            -b {input.TSS_annotations} \
            -m {input.symbol2entrez_mapping} \
            -o {params.output_dir} \
        2> {log}
        """

rule generate_foreground:
    """
    """
    input:
        DEGs = os.path.join(config["output_dir"], "downstream_analysis", "DEA", "{comparison}", "DEA_results.tsv"),
        background_file = rules.generate_background.output.background_file,
        symbol2entrez_mapping = rules.prepare_symbol2entrez_mapping.output.mapping
    output:
        foreground_file = expand(os.path.join(config["output_dir"], "unibind_enrichment", "{{comparison}}", "foreground_{deg_subset}.bed"), deg_subset = ["all", "upregulated", "downregulated"])
    params:
        generate_foreground_script = os.path.join("src/r", "prepare_foreground.R"),
        output_dir = os.path.join(config["output_dir"], "unibind_enrichment", "{comparison}")
    threads: 1
    log:
        os.path.join(config["logs_dir"], "unibind_TFBS_enrichment", "generate_foreground_{comparison}.log")
    benchmark:
        os.path.join(config["benchmarks_dir"], "unibind_TFBS_enrichment", "generate_foreground_{comparison}.txt")
    conda:
        "../envs/downstream.yaml"
    shell:
        """
        Rscript {params.generate_foreground_script} \
            -i {input.DEGs} \
            -b {input.background_file} \
            -m {input.symbol2entrez_mapping} \
            -o {params.output_dir} \
        2> {log}
        """

rule TFBS_enrichment:
    """
    Run the UniBind TFBS enrichment analysis for each comparison's DEGs.
    """
    input:
        repository_cloned_flag_file = rules.get_unibind_TFBS_enrichment_repo.output.repository_cloned_flag_file,
        lola_db = rules.get_LOLA_database_for_unibind_enrichment.output.lola_db,
        foreground_file = os.path.join(config["output_dir"], "unibind_enrichment", "{comparison}", "foreground_{deg_subset}.bed"),
        background_file = rules.generate_background.output.background_file,
        DEA = os.path.join(config["output_dir"], "downstream_analysis", "DEA", "{comparison}", "DEA_results.tsv")
    output:
        enrichment_results = os.path.join(config["output_dir"], "unibind_enrichment", "{comparison}", "{deg_subset}", "allEnrichments.tsv")
    params:
        output_dir = os.path.join(config["output_dir"], "unibind_enrichment", "{comparison}", "{deg_subset}"),
        enrichment_script = os.path.join("src/r", "unibind_enrichment", "bin", "UniBind_enrich.sh")
    threads: 1
    log:
        os.path.join(config["logs_dir"], "unibind_TFBS_enrichment", "{comparison}_{deg_subset}_enrichment.log")
    benchmark:
        os.path.join(config["benchmarks_dir"], "unibind_TFBS_enrichment", "{comparison}_{deg_subset}_enrichment.txt")
    container:
        "docker://cbgr/unibind_enrichment:0.2"
    shell:
        """
        n_TSSs=$(wc -l {input.foreground_file} | awk '{{print $1}}')

        if [ $n_TSSs -eq 0 ] ; then
            echo "userSet\tdbSet\tcollection\tpValueLog\toddsRatio\tsupport\trnkPV\trnkOR\trnkSup\tmaxRnk\tmeanRnk\tb\tc\td\tdescription\tcellType\ttissue\tantibody\ttreatment\tdataSource\tfilename\tsize\n" \
            > {output.enrichment_results}
        else 
            {params.enrichment_script} \
                oneSetBg \
                {input.lola_db} \
                {input.foreground_file} \
                {input.background_file} \
                {params.output_dir} \
            2> {log}
        fi
        """

def aggregate_enrichment_results(wildcards):
    checkpoint_output = checkpoints.DEA.get(**wildcards).output[0]
    out = expand(
        os.path.join(
            config["output_dir"],
            "unibind_enrichment",
            "{comparison}",
            "{deg_subset}",
            "allEnrichments.tsv"
        ), comparison = glob_wildcards(
            os.path.join(
                checkpoint_output,
                "{comparison}",
                "DEA_results.tsv")).comparison,
            deg_subset = ["all", "upregulated", "downregulated"]
    )
    return out

rule generate_TFBS_enrichment_summary_plots:
    """
    """
    input:
        aggregate_enrichment_results
    output:
        summary_plot = os.path.join(config["output_dir"], "unibind_enrichment", "summary_plots", "{deg_subset}", "summary_dotplot_all.pdf"),
        upset_plot = os.path.join(config["output_dir"], "unibind_enrichment", "upset_plots", "{deg_subset}", "upset_plot_all_comparisons.pdf")
    params:
        TFBS_enrichment_summary_plot_script = os.path.join("src/r", "TFBS_enrichment_summary.R"),
        TFBS_enrichment_upset_plot_script = os.path.join("src/r", "upset_plot.R"),
        input_dir = os.path.join(config["output_dir"], "unibind_enrichment"),
        summary_output_dir = os.path.join(config["output_dir"], "unibind_enrichment", "summary_plots"),
        upset_plots_output_dir = os.path.join(config["output_dir"], "unibind_enrichment", "upset_plots")
    threads: 1
    log:
        os.path.join(config["logs_dir"], "unibind_TFBS_enrichment", "TFBS_summary_plots_{deg_subset}.log")
    benchmark:
        os.path.join(config["benchmarks_dir"], "unibind_TFBS_enrichment", "TFBS_summary_plots_{deg_subset}.txt")
    conda:
        "../envs/downstream.yaml"
    shell:
        """
        Rscript {params.TFBS_enrichment_summary_plot_script} \
                -i {params.input_dir} \
                -c {wildcards.deg_subset} \
                -o {params.summary_output_dir}/{wildcards.deg_subset}/

        Rscript {params.TFBS_enrichment_upset_plot_script} \
            -i {params.input_dir} \
            -c {wildcards.deg_subset} \
            -o {params.upset_plots_output_dir}/{wildcards.deg_subset}/
        """