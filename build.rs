// The git commit for the provenance record (mmio::provenance!() reads MMIO_GIT).
fn main() {
    mmio::build::emit_git();
}
