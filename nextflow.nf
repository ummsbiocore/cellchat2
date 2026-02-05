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

script:

threads = task.cpus
source_cells = params.sources_use ?: 'FALSE'
target_cells = params.targets_use ?: 'FALSE'
"""
rds_file="\$(which create_cellchat_obj.R)"

sed -i 's/\\r${'$'}//' "\${rds_file}"

create_cellchat_obj.R ${seurat_obj} ${params.ident} ${params.organism} ${params.db_type} ${threads} ${params.smooth} \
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
