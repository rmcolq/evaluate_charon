// The --input samplesheet rows, read and checked once per run by input_rows() (modules/utils.nf) and kept here, as
// module functions cannot hold state. Settings that depend on it (paired_input(), minimap2_preset(), ...) are called
// in many places, including task scripts.
class Samplesheet {
    static List rows = null
}
