/*
 * Output destinations and Metamist names, shared by main.nf and stripy_index.nf. Each destination is worked out
 * here and carried in meta: publishDir (conf/base.config) and the record specs both read them from there, so
 * they can't drift apart.
 */

def bucketLevel() {
    params.accessLevel == 'test' ? 'test' : 'main'
}

def metamistProject(ds) {
    params.accessLevel == 'test' ? "${ds}-test" : ds
}

// a dataset's bucket: '' (main) or 'web'. <output_root>/<ds>/<bucket> for local runs. No -analysis bucket: PAM
// gives reviewers access to the main bucket when they need it
def bucket(ds, kind) {
    def name = kind ? "${bucketLevel()}-${kind}" : bucketLevel()
    params.output_root
        ? uriOf(file(params.output_root).resolve(ds).resolve(name))
        : "gs://cpg-${ds}-${name}"
}

// where a dataset's STRipy outputs go in a bucket: stripy/, or exome/stripy/ for exomes, as cpg-flow-stripy (cpg-flow
// puts every sequencing type but genome in its own directory), so the two can't overwrite each other
def stripyDir(ds, kind) {
    def subdir = params.sequencing_type == 'genome' ? '' : "/${params.sequencing_type}"
    "${bucket(ds, kind)}${subdir}/stripy".toString()
}

// what a dataset's web bucket is served as
def webUrl(ds) {
    "https://${bucketLevel()}-web.populationgenomics.org.au/${ds}"
}

// gs://bucket/path for cloud paths (Path.toString() drops the scheme), a plain path locally
def uriOf(path) {
    path.scheme == 'file' ? path.toString() : path.toUriString()
}

// report type -> loci, for the report types in scope for a dataset
def listsInScope(ds) {
    params.loci_list_datasets
        .findAll { _type, datasets -> ds in datasets }
        .collectEntries { type, _datasets -> [(type): params.loci_lists[type]] }
}

// the IDs in a param: a comma/space separated string from the command line, or a list from a params file. The params are
// declared String, so Nextflow has already made a list into the text '[ID1, ID2]' by the time it gets here
def idList(param) {
    param.toString().replaceAll(/[\[\]]/, '').tokenize(', ')
}

def toJson(value) {
    groovy.json.JsonOutput.toJson(value)
}

// a dataset's index destinations, and the report types it shows
def indexMeta(ds) {
    def webDir = stripyDir(ds, 'web')
    [
        dataset: ds,
        project: metamistProject(ds),
        webRoot: bucket(ds, 'web'),
        webUrl: webUrl(ds),
        indexDir: "${webDir}/${params.loci_version}".toString(),
        latestDir: webDir,
        index: "${webDir}/${params.loci_version}/${ds}_index.html".toString(),
        latest: "${webDir}/${ds}_index.html".toString(),
        lists: listsInScope(ds),
    ]
}
