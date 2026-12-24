# Gene Ontology (GO) reference

This directory documents the Gene Ontology ontology file used or
optionally required by the project.

## Reference file

-   **File:** `go-basic.obo`
-   **Format:** OBO 1.4
-   **Resource:** Gene Ontology Consortium
-   **Recommended edition:** `go-basic`

The `go-basic` edition is the acyclic/basic GO ontology recommended by
the Gene Ontology Consortium for most GO annotation tools.

## Download

The ontology file is not stored in this GitHub repository. Download it
from the official Gene Ontology source:

-   Official download information:
    https://geneontology.org/docs/download-ontology/
-   Direct download:
    https://current.geneontology.org/ontology/go-basic.obo

### Linux / WSL

From the project root, run:

``` bash
mkdir -p data/reference/GO
wget -O data/reference/GO/go-basic.obo \
  https://current.geneontology.org/ontology/go-basic.obo
```

Alternatively, use `curl`:

``` bash
mkdir -p data/reference/GO
curl -L \
  https://current.geneontology.org/ontology/go-basic.obo \
  -o data/reference/GO/go-basic.obo
```

## Reproducibility

The `current` download URL points to the latest available ontology and
may change over time. For a reproducible analysis, record the download
date and, where possible, use a dated Gene Ontology release matching the
annotations used in the analysis.

After downloading, record the file checksum:

``` bash
md5sum data/reference/GO/go-basic.obo
```

Do not describe this ontology as a required pipeline input unless the
project scripts or analysis steps actually use it.
