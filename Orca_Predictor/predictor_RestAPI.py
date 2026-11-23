'''RESTful Test Evaluator Utilizing Flask'''
import sys
import json
from flask import Flask, request

from config import HELP_FILE, PREDICTOR_NAME, SUPPORTED_REQUEST_FORMATS, SUPPORTED_RESPONSE_FORMATS
from error_checking_functions import *
from schema_validation import *
from predictor_content_handler import decode_request, encode_response

from orca_model import orca_prediction
#this patch allows the msgpack-numpy
import msgpack_numpy as m
m.patch()

# --- Flask App and Central Error Handler ---
app = Flask(__name__)
# One of these works to maintain order when using jsonify()
app.config["JSON_SORT_KEYS"] = False
app.json.sort_keys = False

def create_error_response(error_key, messages, status_code):
    """ 
    Formats error response into a standardized JSON structure.
    
    Args:
        error_key (str): The category of the error (e.g. 'bad_prediction_request', 'prediction_request_failed').
        messages (list or str): A list of error message strings or a single message.
        status_code (int): Standard HTTP error status code based on the error.
    
    Returns:
        dict: A dictionary formatted for the standardized JSON error response.
    """
    if not isinstance(messages, list):
        messages = [str(messages)]
    error_payload = {"error": [{error_key: msg} for msg in messages]}
    print(error_payload)
    return error_payload, status_code

@app.errorhandler(APIError)
def handle_api_error(error):
    """This single handler catches all of our custom API errors."""
    # Get raw payload and status code
    payload, status_code = create_error_response(error.error_key, error.message, error.status_code)
    
    return encode_response(
        payload, 
        status_code=status_code,
        isError=True,
        predictor_name=PREDICTOR_NAME)
    

@app.after_request
def after_request_callback(response):
    """This function runs after each request is processed."""
    print(f"\n--- Sending predictions back to Evaluator. ---")
    print(f"--- Request Complete. {PREDICTOR_NAME} Predictor is listening on http://{predictor_ip}:{predictor_port} ---\n")
    return response

# --- API Endpoints ---
@app.route('/formats', methods=['GET'])
def formats_endpoint():
    """Provides the Predictor's supported formats"""
    supported_fmts = {
        "predictor_supported_request_formats": SUPPORTED_REQUEST_FORMATS,
        "predictor_supported_response_formats": SUPPORTED_RESPONSE_FORMATS
    }
    try:
        return encode_response(
            supported_fmts,
            status_code=200,
            predictor_name=PREDICTOR_NAME,
            supported_response_formats=SUPPORTED_RESPONSE_FORMATS)
    except Exception as e:
        raise ServerError(f"Error serializing supported format for /format endpoint: {e}")

@app.route('/help', methods=['GET'])
def help_endpoint():
    """Provides the Predictor's help/metadata information."""
    try:
        with open(HELP_FILE, 'r') as f:
            help_data = json.load(f)
        return encode_response(
            help_data,
            status_code=200,
            predictor_name=PREDICTOR_NAME,
            supported_response_formats=SUPPORTED_RESPONSE_FORMATS)
    except Exception as e:
        raise ServerError(f"Error reading help file: {e}")

@app.route('/predict', methods=['POST'])
def predict():
    """The main endpoint for receiving sequences and returning predictions."""
    try:
        # Decode incoming request (JSON or MsgPack)
        evaluator_request = decode_request(SUPPORTED_REQUEST_FORMATS)

        # Validate high-level schema; raises APIError on problems
        validate_request_payload(evaluator_request)

        readout_type = evaluator_request.get('readout')

        # For ORCA we *only* support interaction_matrix
        if readout_type != "interaction_matrix":
            raise PredictionFailedError(
                f"ORCA only supports readout = 'interaction_matrix'. "
                f"Received readout = '{readout_type}'."
            )

        for task in evaluator_request['prediction_tasks']:
            if task.get('type').lower() not in ["conformation_chromatin"]:
                raise PredictionFailedError(
                    f"ORCA only supports prediction type = 'conformation_chromatin'. "
                    f"Received prediction type = '{task.get('type')}'."
                )

     
        # TODO: Implement support for prediction_ranges for interaction_matrix readout type.
        # For now, reject requests that include non-empty prediction_ranges, 
        # since we don't want to silently ignore them.
        prediction_ranges = evaluator_request.get('prediction_ranges', {})
        if any(pr for pr in prediction_ranges.values()):
            raise PredictionFailedError(
                f"ORCA currently does not support prediction_ranges. "
                f"Please send the request without prediction_ranges or with empty prediction_ranges (e.g. {{'seq1': [], 'seq2': []}})."
            )
        
        # Preprocess sequences (flanks, prediction_ranges, etc.)
        # sequences: dict {seq_id: dna_string}
        sequences = preprocess_data(evaluator_request)

        # ---- Assemble response ----
        json_return = {
                'predictor_name': PREDICTOR_NAME,
                "bin_size": 4000,
                # Prediction task is an array of objects for all requested tasks
                "prediction_tasks": [],
        }

        # Cache model outputs per *resolved* cell type so repeated tasks on the
        # same cell type don't re-run the forward pass. Key on the resolved model
        # ("HFF" vs "H1-ESC"), not the requested string, since orca_model maps
        # anything != "HFF" to the H1-ESC model.
        prediction_cache = {}  # resolved cell type -> (preds dict, cell_type_actual)
 
        # Determine serialization once; it doesn't change between tasks.
        accept_header = request.headers.get("Accept", "").lower()
        send_numpy = "application/msgpack-numpy" in accept_header

        for task in evaluator_request['prediction_tasks']:
            requested_cell_type = task['cell_type']
            resolved_cell_type = "HFF" if requested_cell_type.upper() == "HFF" else "H1-ESC"

            if resolved_cell_type in prediction_cache:
                print("Predictions for this cell type have already been made")
                orca_preds, cell_type_actual = prediction_cache[resolved_cell_type]
            else:
                print("Making predictions for current prediction task")
                # orca_prediction expects a dict {seq_id: dna_string}
                orca_preds, cell_type_actual = orca_prediction(sequences, requested_cell_type)
                prediction_cache[resolved_cell_type] = (orca_preds, cell_type_actual)
 
            # msgpack-numpy sends arrays as-is; otherwise convert to lists for JSON/msgpack
            if send_numpy:
                orca_preds_serializable = orca_preds
            else:
                orca_preds_serializable = {k: v.tolist() for k, v in orca_preds.items()}

            current_prediction_task = {
                "name": task["name"],
                "type_requested": task['type'],
                "type_actual": ['hi-c'], 
                "cell_type_requested": task['cell_type'],
                "cell_type_actual": cell_type_actual, 
                'species_requested': task['species'],
                'species_actual': 'homo_sapiens',
                'scale_prediction_requested': task.get('scale', None),
                'scale_prediction_actual': 'log',
                # dict: seq_id -> list[list[float]]
                'predictions': orca_preds_serializable
            }

            json_return["prediction_tasks"].append(current_prediction_task)


        # Success: encode based on Accept header (JSON or MsgPack)
        return encode_response(
            json_return,
            status_code=200,
            predictor_name=PREDICTOR_NAME,
            supported_response_formats=SUPPORTED_RESPONSE_FORMATS
        )

    except Exception as e:
        # Known API errors
        if isinstance(e, APIError):
            raise e
        # Anything else -> 500
        raise ServerError(f"An unexpected internal error occurred: {e}.")
    
    
if __name__ == "__main__":
    if len(sys.argv) != 3:
        print(f"Invalid arguments! Arguments must have: <container image/python script> <ip_address> <port>")
        sys.exit(1)
        
    predictor_ip = sys.argv[1]
    predictor_port = int(sys.argv[2])
    app.run(host=predictor_ip, port=predictor_port)
