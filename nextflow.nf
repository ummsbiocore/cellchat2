$HOSTNAME = ""
params.outdir = 'results'  


if (!params.rds_file){params.rds_file = ""} 

g_3_0_g_1 = file(params.rds_file, type: 'any')

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 8
    $MEMORY = 60 
}
//* platform
//* platform
//* autofill

process create_cellchat_obj {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /.*_cellchat.rds$/) "single_sample_analysis/$filename"}
publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /signalling_scripts\/.*.rmd$/) "scripts/$filename"}
input:
 path seurat_obj

output:
 path "*_cellchat.rds"  ,emit:g_1_rdsFile00 
 path "signalling_scripts/*.rmd"  ,emit:g_1_rMarkdown11 
 path "cellchat_list.rds"  ,emit:g_1_rdsFile20_g_5 

container 'quay.io/viascientific/cellchat2:2.0.0'

when:
params.run_cellchat2 == "yes"

script:

// CellChat2 params
//* params.ident =  "sctype_classification"  //* @input @label:"Cell labels" @description:"Cell label column name"
//* params.db_type =  "all"  //* @dropdown @label:"Ligand-receptor type" @options:"all","except_nonprotein","Secreted Signaling","ECM-Receptor","Cell-Cell Contact","Non-protein Signaling" @description:"Subset CellChatDB by ligand-receptor type"
//* params.smooth =  "no"  //* @dropdown @label:"Project expression data onto PPI network?" @options:"yes","no" @description:"A diffusion process is used to smooth genes’ expression values based on their neighbors’ defined in a high-confidence experimentally validated protein-protein network. This function is useful when analyzing single-cell data with shallow sequencing depth because the projection reduces the dropout effects of signaling genes, in particular for possible zero expression of subunits of ligands/receptors."
//* params.average_method =  "triMean"  //* @dropdown @label:"Method" @options:"triMean","truncatedMean","thresholdedMean","median" @description:"The method for calculating the average gene expression per cell group."
//* params.trim =  "0.1"  //* @input @label:"Trim" @description:"The fraction (0 to 0.25) of observations to be trimmed from each end of x before the mean is computed."
//* params.min_cells =  "10"  //* @input @label:"Min. number of cells" @description:"The minimum number of cells required in each cell group for cell-cell communication."
//* params.cell_groups =  "no"  //* @dropdown @options:"yes","no" @label:"Subset cell groups?" @show_settings:"params.sources_use","params.targets_use"
//* params.sources_use =  ""  //* @input @label:"Source cell groups" @description:"Comma separated index or the name of source cell groups" @optional
//* params.targets_use =  ""  //* @input @label:"Target cell groups" @description:"Comma separated index or the name of target cell groups" @optional

threads = task.cpus
source_cells = params.sources_use ?: 'FALSE'
target_cells = params.targets_use ?: 'FALSE'

// species_map = [
//     "human_hg38_gencode_v32_cellranger_v6"      : "human",
//     "human_hg38_cellranger_GRCh38-2024-A"       : "human",
//     "mouse_mm10_gencode_vm23_cellranger_v6"     : "mouse",
//     "mouse_GRCm39_cellranger_GRCm39-2024-A"      : "mouse"
// ]
// organism = species_map.get(params.genome_build, "human")

"""
rds_file="\$(which create_cellchat_obj.R)"

sed -i 's/\\r${'$'}//' "\${rds_file}"

create_cellchat_obj.R ${seurat_obj} ${params.ident} ${params.species} ${params.db_type} ${threads} ${params.smooth} \
    ${params.cell_groups} ${source_cells} ${target_cells} ${params.trim} ${params.min_cells}

rmd_file="\$(which signalling.rmd)"
mkdir -p signalling_scripts

cp "\${rmd_file}" signalling_scripts/
"""

}


process cellchat_comparison {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /scripts\/.*.rmd$/) "scripts/$filename"}
publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /report_input_files\/.*.rds$/) "comparison_analysis_result/$filename"}
input:
 path rds

output:
 path "scripts/*.rmd"  ,emit:g_5_rMarkdown00 
 path "report_input_files/*.rds"  ,emit:g_5_rdsFile11 


script:

"""
ls
files=( cellchat_list.rds )
echo "\${files[@]}"
SAMPLES=()

rmd_file="\$(which compare.rmd)"
mkdir -p report_input_files
mkdir -p scripts

cp "\${rmd_file}" scripts/
cp "\${files[@]}" report_input_files/

"""
}


workflow {


create_cellchat_obj(g_3_0_g_1)
g_1_rdsFile00 = create_cellchat_obj.out.g_1_rdsFile00
g_1_rMarkdown11 = create_cellchat_obj.out.g_1_rMarkdown11
g_1_rdsFile20_g_5 = create_cellchat_obj.out.g_1_rdsFile20_g_5


cellchat_comparison(g_1_rdsFile20_g_5.collect())
g_5_rMarkdown00 = cellchat_comparison.out.g_5_rMarkdown00
g_5_rdsFile11 = cellchat_comparison.out.g_5_rdsFile11


}

workflow.onComplete {
println "##Pipeline execution summary##"
println "---------------------------"
println "##Completed at: $workflow.complete"
println "##Duration: ${workflow.duration}"
println "##Success: ${workflow.success ? 'OK' : 'failed' }"
println "##Exit status: ${workflow.exitStatus}"
}
