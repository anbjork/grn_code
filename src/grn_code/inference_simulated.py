

def inference_simulated(output_path, inference_entries):
    '''inference_entries: list of (function, dataset_filter or None), see
    pipeline_code.as_inference_entries'''

    (output_path / 'inferences.pkl').unlink(missing_ok=True)

    from grn_code.pipeline_code import inference
    for inference_function, dataset_filter in inference_entries:
        inference(
            data_path = output_path / 'preprocessed_data.pkl',
            output_path = output_path / 'inferences.pkl',
            method_function = inference_function,
            dataset_filter = dataset_filter,
            )
