negbin_prob = 0.5
cell_count = 180



from collections.abc import Callable
from typing import Any
InferenceMethod = Callable[[Any], dict[str, Any]]




def configure():

    # The data cases currently active in analyses/data_cases
    data_cases = {
            'easy': {
                'negbin_prob': negbin_prob,
                'dispersion': 0.1,
                'cell_count': cell_count,
                'snr': 0.5,
                },
            'lower snr 0.015': {
                'negbin_prob': negbin_prob,
                'dispersion': 0.1,
                'cell_count': cell_count,
                'snr': 0.015,
                },
            'higher dropout 70': {
                'negbin_prob': negbin_prob,
                'dispersion': 70,
                'cell_count': cell_count,
                'snr': 0.5,
                },
            'hard': {
                'negbin_prob': negbin_prob,
                'dispersion': 70,
                'cell_count': cell_count,
                'snr': 0.015,
                },
            }


    repeats = 5
    parameter_sets = []
    from copy import deepcopy
    for data_case, parameters in data_cases.items():
        parameters['data_case'] = data_case
        for ii in range(repeats):
            parameters['replicate'] = ii
            parameter_sets.append(deepcopy(parameters))


    preprocessing_options = {
            'cell normalised': [True],
            'read normalised': [False],
            'transform 1': ['log1p'],
            'transform 2': ['none', 'zscores'],
            'pseudo_bulk': [False],
            'shuffle': [False],
            'compute differences': [False],
            }




    from grn_code import inference_functions as functions
    from local_imports import lasso_paths_dir

    def lasso_factory(density):
        def f(*args, **kwargs):
            return functions.lasso_T_density(
                    *args, **kwargs, target_density=density
                    )
        return f
    densities  = [0.3, 1, 10]
    lassos = [lasso_factory(density) for density in densities]

    # Binds where the regularisation paths are saved, since the pipeline
    # only keeps the returned networks
    def lasso_T_cv_path(data):
        return functions.lasso_T_cv_path(
                data, path_output_dir = lasso_paths_dir)

    inference_functions: list[InferenceMethod] = [
            lasso_T_cv_path,
            functions.fast_methods_inference,
            functions.random_inference,
            functions.correlation_inference,
            # Different signature, handled in the pipeline. See data_cases.
            functions.perfect_inference,  # pyright: ignore
            *lassos,
            ]



    config = {
            'preprocessing_options': preprocessing_options,
            'inference_functions': inference_functions,
            'parameter_sets': parameter_sets,
            }
    fts = [repr(f) for f in inference_functions]
    config_for_serialisation = {
            'preprocessing_options': preprocessing_options,
            'parameter_sets': parameter_sets,
            'inference_functions__traces_for_serialisation': fts,
            }

    return config, config_for_serialisation
