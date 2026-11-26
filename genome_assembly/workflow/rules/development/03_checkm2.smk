rule flye:
    input:
        chopper_filt_reads = expand("results/{run_id}/filtering/{seq_id}_filt.fastq.gz", run_id=RUN_ID, seq_id=FASTQ.seq_id),
    output:
        assembly = "results/{run_id}/flye/assembly.fasta",

    params:
        read_error = 10**(-config["min_quality"]/10),
        genome_size = config["genome_size"],
        out_dir = directory("results/{run_id}/flye"),

    threads: config["threads"],

    conda:
        "../envs/flye.yaml"

    shell: """flye \
            --nano-hq {input.chopper_filt_reads} \
            --read-error {params.read_error} \
            --genome-size {params.genome_size} \
            --iterations 3 \
            --out-dir {params.out_dir} \
            --threads {threads} """