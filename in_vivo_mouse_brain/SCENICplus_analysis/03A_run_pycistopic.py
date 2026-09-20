#!/usr/bin/env python3
"""Create a cisTopic object, fit candidate MALLET models, and save the selected model."""

import os
import pickle
import time
import warnings
from pathlib import Path

import pandas as pd
from scipy.io import mmread
from scipy.sparse import csr_matrix
from pycisTopic.cistopic_class import create_cistopic_object
from pycisTopic.lda_models import evaluate_models, run_cgs_models_mallet

warnings.simplefilter("ignore")

# Input/output settings
COUNT_MATRIX = "peak_counts.mtx"
CELL_METADATA = "cell_metadata.csv"
PEAK_NAMES = "peak_names.csv"
BLACKLIST = "/mnt/data1/william/Multiome_NT_seq_project/mouse_genome/mm10-blacklist.v2.bed"
OUT_DIR = Path("pycistopic_outs")
TMP_DIR = "/mnt/data1/william/tmp"
MALLET_PATH = "/mnt/data1/william/SCENICplus_analysis/Mallet-202108/bin/mallet"

# Topic-model settings
N_TOPICS = [5, 10, 20, 30, 40, 50]
N_CPU = 24
N_ITER = 500
RANDOM_STATE = 555
MALLET_MEMORY = "500G"


def main():
    start = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    (OUT_DIR / "models").mkdir(exist_ok=True)
    os.environ["MALLET_MEMORY"] = MALLET_MEMORY

    print("Loading count matrix and metadata...", flush=True)
    counts = csr_matrix(mmread(COUNT_MATRIX))
    cells = pd.read_csv(CELL_METADATA, index_col=0)
    peaks = pd.read_csv(PEAK_NAMES, index_col=0)
    cells.index = cells.index.astype(str)
    peaks.index = peaks.index.astype(str)

    expected = (len(peaks), len(cells))
    if counts.shape == expected[::-1]:
        print(f"Transposing count matrix from {counts.shape} to {expected}", flush=True)
        counts = counts.T.tocsr()
    elif counts.shape != expected:
        raise ValueError(f"Count matrix is {counts.shape}; expected regions x cells = {expected}")

    print("Creating cisTopic object...", flush=True)
    cistopic_obj = create_cistopic_object(
        fragment_matrix=counts, path_to_blacklist=BLACKLIST,
        cell_names=cells.index.tolist(), region_names=peaks.index.tolist()
    )
    cistopic_obj.add_cell_data(cells)
    print(cistopic_obj, flush=True)

    print("Running MALLET topic models...", flush=True)
    models = run_cgs_models_mallet(
        cistopic_obj, n_topics=N_TOPICS, n_cpu=N_CPU, n_iter=N_ITER,
        random_state=RANDOM_STATE, alpha=50, alpha_by_topic=True,
        eta=0.1, eta_by_topic=False, tmp_path=TMP_DIR,
        save_path=str(OUT_DIR), mallet_path=MALLET_PATH
    )

    print("Evaluating models and selecting the final model...", flush=True)
    model = evaluate_models(
        models, select_model=None, return_model=True,
        metrics=["Arun_2010", "Cao_Juan_2009", "Minmo_2011", "loglikelihood"],
        plot_metrics=False, save=str(OUT_DIR / "models" / "model_selection.pdf")
    )
    cistopic_obj.add_LDA_model(model)

    with open(OUT_DIR / "models.pkl", "wb") as handle:
        pickle.dump(models, handle)
    with open(OUT_DIR / "cisTopicObject.pkl", "wb") as handle:
        pickle.dump(cistopic_obj, handle)

    print(f"Topic modeling complete in {(time.time() - start) / 60:.1f} minutes", flush=True)
    print(f"Checkpoint: {OUT_DIR / 'cisTopicObject.pkl'}", flush=True)


if __name__ == "__main__":
    main()
