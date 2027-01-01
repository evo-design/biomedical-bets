"""Step 3: context for MANBAL and TMTC3 (localization and topology), from public resources (seconds).
Outputs: results/context_opencell.tsv (OpenCell targets whose pull-downs recover MANBAL or TMTC3),
results/context_hpa.tsv (Human Protein Atlas immunofluorescence locations), results/context_uniprot.tsv (MANBAL
length and membrane-spanning segment)."""
import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DL, write_tsv  # noqa: E402

C = DL / "context"
oc = pd.read_csv(C / "opencell-protein-interactions.csv")
oc = oc[oc.interactor_gene_name.isin(["MANBAL", "TMTC3"]) | oc.target_gene_name.isin(["MANBAL", "TMTC3"])]
write_tsv(oc[["target_gene_name", "interactor_gene_name", "pval", "enrichment"]]
          .sort_values(["interactor_gene_name", "target_gene_name"]), "context_opencell.tsv")

hpa = pd.read_csv(C / "subcellular_location.tsv.zip", sep="\t")
write_tsv(hpa[hpa["Gene name"].isin(["MANBAL", "TMTC3"])][["Gene name", "Reliability", "Main location",
                                                             "Additional location"]], "context_hpa.tsv")

u = json.loads((C / "Q9NQG1.json").read_text())
tm = [f for f in u["features"] if f["type"] == "Transmembrane"]
write_tsv(pd.DataFrame([dict(accession=u["primaryAccession"], gene=u["genes"][0]["geneName"]["value"],
                             length=u["sequence"]["length"], n_transmembrane=len(tm),
                             tm_start=tm[0]["location"]["start"]["value"], tm_end=tm[0]["location"]["end"]["value"],
                             entry_version=u["entryAudit"]["entryVersion"])]), "context_uniprot.tsv")
