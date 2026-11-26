rule funannotate_clean:
    input:
        assembly = "results/{run_id}/flye/assembly.fasta",
    output:
        cleaned_assembly = "results/{run_id}/funannotate/assembly_cleaned.fasta",
    
    conda:
        "../envs/funannotate.yaml"

    threads: config["threads"]

    shell:  """
            funannotate2 clean \
                -f {input.assembly} \
                -o {output.cleaned_assembly} \
                --minlen 1000 \
                --pident 95 \
                --cov 95 \
                --cpus {threads}
            """