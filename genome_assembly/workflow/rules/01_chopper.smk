rule chopper:
    input:
        reads = config["seq_dir"]+"/{seq_id}.fastq.gz",
    output:
        chopper_filt_reads = temp("results/{run_id}/filtering/{seq_id}_filt.fastq.gz"),

    params:
        min_length = config["min_length"],
        min_quality = config["min_quality"],
        dcs_ref = "resources/DCS.fasta",

    threads: config["threads"]
    
    conda:
        "../envs/chopper.yaml"

    shell: """
        chopper \
            -i {input.reads} \
            -q {params.min_quality} \
            --minlength {params.min_length} \
            --contam {params.dcs_ref} \
            -t {threads} \
            | gzip > {output.chopper_filt_reads}
    """
