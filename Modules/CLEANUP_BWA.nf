process CLEANUP_BWA {
    label 'process_low'
    executor 'local' 
    
    input:
    val(meta)
    
    output:
    val(true)
    
    script:
    """
    # Clean up BWA_MEM work directories for this sample
    WORK_DIR="${workflow.workDir}"
    if [ -d "\$WORK_DIR" ]; then
        echo "Searching for BWA_MEM work directories for ${meta.patient}_${meta.sample}_${meta.status}..."
        
        find "\$WORK_DIR" -type f -name ".command.sh" 2>/dev/null | while read cmdfile; do
            if grep -q "bwa-mem2 mem" "\$cmdfile" && grep -q "${meta.patient}_${meta.sample}_${meta.status}_raw.bam" "\$cmdfile"; then
                workdir=\$(dirname "\$cmdfile")
                if [ -f "\$workdir/.exitcode" ] && [ "\$(cat "\$workdir/.exitcode")" = "0" ]; then
                    rm -rf "\$workdir"
                fi
            fi
        done
        
        echo "Cleanup completed for ${meta.patient}_${meta.sample}_${meta.status}"
    fi
    """
}
