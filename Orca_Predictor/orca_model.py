# orca_model.py
import sys, torch, warnings
from selene_sdk.sequences import Genome

ORCA_PATH = "/orca/"
USE_CUDA = torch.cuda.is_available()
sys.path.append(ORCA_PATH)

import orca_predict
orca_predict.load_resources(models=["1M"], use_cuda=USE_CUDA)
from orca_predict import h1esc_1m  # or hff_1m
from orca_predict import hff_1m

def orca_prediction(sequences_dict, cell_type):
    """
    sequences_dict: {seq_id: DNA_string}
    returns: {seq_id: np.ndarray}, each value corresponds to a 4kbp genomic region
    """
    if cell_type.upper() == "HFF":
        model = hff_1m
        print("Loaded HFF model")
        cell_type_actual = "HFF"
    else:
        #Always default to loading the H1-ESC model
        model = h1esc_1m
        if cell_type.upper() not in ("H1-ESC", "H1ESC", "H1_ESC", "H1"):
            print(f"WARNING: no ORCA model for '{cell_type}' -- defaulting to H1-ESC. "
                  f"cell_type_actual will report 'H1-ESC'.")
        print("Loaded H1-ESC model")
        cell_type_actual = "H1-ESC"

    predictions = {}
    for seq_id, seq in sequences_dict.items():
        sequence_encoded = Genome.sequence_to_encoding(seq)[None, :, :]
        

        with warnings.catch_warnings():
            warnings.simplefilter("ignore", category=UserWarning)
            pred = model(torch.FloatTensor(sequence_encoded).transpose(1, 2))
        predictions[seq_id] = pred[0][0].cpu().detach().numpy()
    return predictions, cell_type_actual