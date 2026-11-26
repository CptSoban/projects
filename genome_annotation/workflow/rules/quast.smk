rule busco_datasets:
    output:
        busco_datasets = "resources/busco_datasets.txt"

    shell:
        """
        apptainer exec \
            docker://ezlabgva/busco:v6.1.0_cv3 \
        busco \
            --list-datasets \
        > {output.busco_datasets}
        """

def find_closest_lineage():
    """
    Find the closest lineage dataset for BUSCO
    """
    lineage = config["lineage"]
    lineage_list = lineage.split(",")
    
    with open("resources/busco_datasets.txt") as f:
        datasets = [
            line.strip().lstrip("- ").split(" [")[0]
            for line in f
            if line.strip()
        ]
    
    for tax in reversed(lineage_list):
        for dataset in datasets:
            if dataset.startswith(f"{tax}_"):
                return dataset


rule busco:
    input:
        assembly=config["genome_assembly"],
        busco_datasets = "resources/busco_datasets.txt",
        gff = "results/{run_id}/braker/braker.gff3"
        
    output:
        busco_out=directory("results/{run_id}/busco"),
        task_done=touch("results/{run_id}/busco/task_done.txt")

    params:
        lineage=find_closest_lineage()

    threads:
        config["threads"]

    shell:
        """
        apptainer exec \
            docker://ezlabgva/busco:v6.1.0_cv3 \
        busco \
            -i {input.assembly} \
            -o {wildcards.run_id} \
            --out_path {output.busco_out} \
            -l {params.lineage} \
            -m genome \
            -c {threads} \

            touch {output.task_done}
        """

rule quast:
    input:
        assembly = config["genome_assembly"],
        gff = "results/{run_id}/braker/braker.gff3",
    output:
        quast_out = directory("results/{run_id}/quast"),
        quast_report = "results/{run_id}/quast/report.txt"

    threads: config["threads"]
    conda:
        "../envs/quast.yaml"

    shell: """
        quast \
            {input.assembly} \
            -g {input.gff} \
            --fungus \
            -o {output.quast_out} \
            -t {threads}
    """