include { CHECK_SAMPLESHEET } from './modules/local/check_samplesheet'
include { NICHE_COMPASS } from './modules/local/niche_compass'

workflow {
    CHECK_SAMPLESHEET(channel.fromPath(params.samplesheet).map{samplesheet -> tuple([id: samplesheet.baseName], samplesheet)})
    NICHE_COMPASS(
        CHECK_SAMPLESHEET.out.validatedSheet,
        params.baseDir,
        params.dbDir,
        params.tempDir,
        params.species
    )

    // Print the returned paths
    NICHE_COMPASS.out.figureFolderPath.subscribe { analysisOutput ->
        println("Figure folder path: ${analysisOutput}")
    }
    NICHE_COMPASS.out.modelFolderPath.subscribe { analysisOutput ->
        println("Model folder path: ${analysisOutput}")
    }
}
