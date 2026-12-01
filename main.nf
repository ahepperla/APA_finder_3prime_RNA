#!/usr/bin/env nextflow

include { PACUSAGE } from './workflows/pacusage'

def helpMessage(boolean showHidden) {
    def schema = new groovy.json.JsonSlurper()
        .parse(file("${projectDir}/nextflow_schema.json"))
    def lines = [
        'PACusage: polyadenylation site discovery and differential usage',
        '',
        'Usage:',
        '  nextflow run /path/to/pacusage -profile slurm,apptainer -params-file analysis.yaml -resume',
        '  nextflow run /path/to/pacusage -profile local,conda -params-file analysis.yaml -resume',
        ''
    ]
    def total = 0
    schema.definitions.each { sectionName, group ->
        total += group.properties.size()
        def shown = group.properties.findAll { name, definition ->
            showHidden || !definition.hidden
        }
        if (!shown) {
            return
        }
        lines << "${group.title}:"
        shown.each { name, definition ->
            def defaultText = definition.containsKey('default') ?
                " [default: ${definition.default}]" : ''
            lines << "  --${name.padRight(38)} ${definition.description ?: ''}${defaultText}"
        }
        lines << ''
    }
    if (!showHidden) {
        lines << "Run with --help --show_hidden to list all ${total} parameters."
        lines << ''
    }
    lines.join('\n')
}

workflow {
    if (params.help) {
        // Nextflow 25.10 and later pass command-line values as strings.
        log.info helpMessage(params.show_hidden.toString() == 'true')
    } else {
        PACUSAGE()
    }
}
