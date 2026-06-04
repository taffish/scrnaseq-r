ARG SEURAT_IMAGE=ghcr.io/taffish/seurat:5.5.0-r1
FROM ${SEURAT_IMAGE}

COPY docker/scrnaseq_r_cli.R /opt/scrnaseq-r/bin/scrnaseq_r_cli.R
COPY docker/scrnaseq_r_smoke.R /opt/scrnaseq-r/share/testdata/scrnaseq_r_smoke.R

RUN set -eux; \
    chmod +x /opt/scrnaseq-r/bin/scrnaseq_r_cli.R /opt/scrnaseq-r/share/testdata/scrnaseq_r_smoke.R; \
    for cmd in \
      scrnaseq-r-import \
      scrnaseq-r-qc \
      scrnaseq-r-filter \
      scrnaseq-r-analysis \
      scrnaseq-r-marker \
      scrnaseq-r-annotate \
      scrnaseq-r-summarize \
      scrnaseq-r-versions; \
    do \
      ln -sf /opt/scrnaseq-r/bin/scrnaseq_r_cli.R /usr/local/bin/"${cmd}"; \
    done; \
    scrnaseq-r-versions --tsv | grep -F 'scrnaseq-r' | grep -F '0.1.0' >/dev/null; \
    scrnaseq-r-versions --tsv | grep -F 'Seurat' | grep -F '5.5.0' >/dev/null; \
    scrnaseq-r-import --help >/dev/null; \
    scrnaseq-r-qc --help >/dev/null; \
    scrnaseq-r-filter --help >/dev/null; \
    scrnaseq-r-analysis --help >/dev/null; \
    scrnaseq-r-marker --help >/dev/null; \
    scrnaseq-r-annotate --help >/dev/null; \
    scrnaseq-r-summarize --help >/dev/null; \
    tmp=/tmp/taf-scrnaseq-r-build-smoke; \
    rm -rf "${tmp}"; \
    Rscript /opt/scrnaseq-r/share/testdata/scrnaseq_r_smoke.R "${tmp}"; \
    test -s "${tmp}/analysis/seurat.analysis.rds"; \
    test -s "${tmp}/marker/markers/cluster_markers.tsv"; \
    test -s "${tmp}/annotation/annotation/cluster_annotation.tsv"; \
    rm -rf "${tmp}"

WORKDIR /root

ENV SCRNASEQ_R_HOME=/opt/scrnaseq-r
ENV SCRNASEQ_R_TESTDATA=/opt/scrnaseq-r/share/testdata
ENV TAFFISH_ENV=TAFFISH
ENV TAFFISH_NAME=scrnaseq-r
