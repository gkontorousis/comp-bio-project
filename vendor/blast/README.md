# NCBI BLAST+ provenance

The reported runs used NCBI BLAST+ 2.17.0, specifically the Apple Silicon macOS build. The benchmark invokes `makeblastdb` to prepare the MAP-reference database and `blastn` to search it. [Original NCBI download](https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/2.17.0/ncbi-blast-2.17.0+-aarch64-macosx.tar.gz) · [NCBI release notes](https://www.ncbi.nlm.nih.gov/books/NBK131777/)

The repository README lists downloads by platform and the commands to place both binaries in the local, Git-ignored `vendor/blast/bin/` directory. [BLAST+ setup](../../README.md#set-up-ncbi-blast-2170)
