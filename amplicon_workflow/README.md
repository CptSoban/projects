Amplicon Analyis Workflow Information

This workflow is designed to taxonomically classify amplicons (e.g. full-length 16S rRNA gene).
If you want to analyze duplex basecalled reads, run the duplex\_basecalling workflow beforehand.

It includes steps for:  - Quality and length filtering (chopper v0.10.0)
- Dereplication (vsearch v2.30.0)
- Clustering (vsearch)
- Chimera filtering (vsearch)
- Rereplication
- Taxonomic classification (Emu v3.5.1)



1. Fill in the fields in the config/config.yaml with your information and save it as {NAME}.yaml.
2. Move to the directory amplicon\_workflow/
3. Activate the snakemake environment:

   conda activate snakemake

4. To test the worfklow, perform a dry run with the command:

   snakemake -np

5. To run the workflow, use the command:

   snakemake --use-conda --conda-frontend conda --cores all

6. If the workflow is interrupted you can restart it:

   snakemake --use-conda --conda-frontend conda --cores all --rerun-incomplete

