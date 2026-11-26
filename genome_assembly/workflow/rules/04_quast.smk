rule quast:
    input:
        assembly = "results/{run_id}/flye/assembly.fasta",
        cleaned_assembly = "results/{run_id}/funannotate/assembly_cleaned.fasta",
    output:
        quast_out = directory("results/{run_id}/quast"),
        quast_report = "results/{run_id}/quast/report.txt",
        quast_out_cleaned = directory("results/{run_id}/quast_cleaned"),
        quast_report_cleaned = "results/{run_id}/quast_cleaned/report.txt"
    conda:
        "../envs/quast.yaml"
    shell: """
        quast \
            {input.assembly} \
            -o {output.quast_out};
        quast \
            {input.cleaned_assembly} \
            -o {output.quast_out_cleaned}
        """
    

