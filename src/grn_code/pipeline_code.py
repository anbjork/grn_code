
import anton_util
import json
import subprocess
from datetime import datetime


def save_run_metadata(output_path):
    commit = subprocess.check_output(
        ['git', 'rev-parse', 'HEAD'], text=True
    ).strip()

    metadata = {
        'git_commit': commit,
        'timestamp': datetime.now().isoformat(),
    }

    output_path.mkdir(parents=True, exist_ok=True)
    with open(output_path / 'run_metadata.json', 'w') as f:
        json.dump(metadata, f, indent=2)


def as_inference_entries(inference_functions):
    '''
    Config entries are a function, or (function, dataset_filter). A
    dataset_filter is {preprocessing option: [allowed values]}; the method
    runs only on datasets whose preprocessing matches every key. No filter
    means all datasets. Returns a list of (function, filter or None).
    '''
    entries = []
    for entry in inference_functions:
        if callable(entry):
            entries.append((entry, None))
        elif (isinstance(entry, tuple) and len(entry) == 2
                and callable(entry[0]) and isinstance(entry[1], dict)):
            entries.append(entry)
        else:
            raise TypeError(
                    'inference_functions entries must be a function or '
                    f'(function, dataset_filter), got {entry!r}')
    return entries


def check_dataset_filters(entries, preprocessing_options):
    '''
    Before running anything: every filter key is a preprocessing option,
    every allowed value is configured for it, and every filter matches at
    least one preprocessing combination.
    '''
    from grn_code.preprocess_simulated_data_and_networks import (
            OPTION_KEYS, expand_combinations)
    combinations = expand_combinations(preprocessing_options)
    for f, dataset_filter in entries:
        if dataset_filter is None:
            continue
        name = f.__name__
        for key, allowed in dataset_filter.items():
            if key not in OPTION_KEYS:
                raise ValueError(
                        f'{name}: filter key {key!r} is not a preprocessing '
                        f'option; options are {list(OPTION_KEYS)}')
            if not isinstance(allowed, list) or not allowed:
                raise ValueError(
                        f'{name}: filter values for {key!r} must be a '
                        f'non-empty list, got {allowed!r}')
            configured = [c[key] for c in combinations]
            for value in allowed:
                if not any(_same(value, v) for v in configured):
                    raise ValueError(
                            f'{name}: filter value {value!r} for {key!r} is '
                            'not in the preprocessing options')
        n = sum(_matches(c, dataset_filter) for c in combinations)
        if n == 0:
            raise ValueError(
                    f'{name}: filter {dataset_filter} matches no '
                    'preprocessing combination')
        print(f'{name}: filter {dataset_filter} matches {n} of '
                f'{len(combinations)} preprocessing combinations')


def _same(a, b):
    # Keep False and 0 (True and 1) apart
    return type(a) is type(b) and a == b


def _matches(combination, dataset_filter):
    return all(any(_same(combination[k], v) for v in allowed)
            for k, allowed in dataset_filter.items())


def dataset_matches(meta, dataset_filter):
    '''Match a dataset's meta data against a filter on option keys'''
    from grn_code.preprocess_simulated_data_and_networks import meta_label
    if dataset_filter is None:
        return True
    return _matches(
            {k: meta[meta_label(k)] for k in dataset_filter}, dataset_filter)


def run_pipeline(
        config,
        output_base_path,
        ):

    entries = as_inference_entries(config['inference_functions'])
    check_dataset_filters(entries, config['preprocessing_options'])

    def handle_perfect_inference(entries):
        matches = [
                ii for ii, (f, _) in enumerate(entries)
                if f.__name__ == 'perfect_inference'
                ]
        if len(matches) > 1:
            raise ValueError('Multiple perfect_inference functions found')
        for ii in matches:
            previous_inference_function, dataset_filter = entries[ii]
            def perfect_inference(data):
                return previous_inference_function(
                        data,
                        location_of_cheat_sheet = pipeline_output_path,
                        )
            entries[ii] = (perfect_inference, dataset_filter)

    pipeline_output_path = output_base_path / 'in_pipeline'
    pipeline_output_path.mkdir(exist_ok=True, parents=True)


    save_run_metadata(output_base_path)

    p = pipeline_output_path / 'simulation_specifications.pkl'
    try:
        simulation_specifications = anton_util.unpickle_object(p)
        print(f'Reading existing simulation config at \n{p}')
    except FileNotFoundError:
        from grn_code.data_simulation import configuration_imports as ci
        simulation_specifications = ci.initialise_simulations(
                parameter_sets = config['parameter_sets'],
                base_path = pipeline_output_path,
                )
        anton_util.pickle_object(simulation_specifications, p)
        print(f'Existing config not found at \n{p}\n. Creating a new one')



    import grn_code.data_simulation.simulate_genespider as simulate_genespider
    simulation_specifications = simulate_genespider.main(
            output_path = pipeline_output_path,
            job_specifications = simulation_specifications,
            )
    anton_util.pickle_object(
            simulation_specifications,
            pipeline_output_path / 'simulation_specifications.pkl'
            )

    import grn_code.data_simulation.gather_simulation_data as gather_simulation_data
    gather_simulation_data.main(
            output_path = pipeline_output_path,
            simulation_specifications = simulation_specifications,
            )

    # raise RuntimeError('Debug: Stop after gathering simulation data')

    import grn_code.preprocess_simulated_data_and_networks as psdn
    psdn.main(
            output_path = pipeline_output_path,
            preprocessing_options = config['preprocessing_options'],
            )

    handle_perfect_inference(entries)
    from grn_code.inference_simulated import inference_simulated
    inference_simulated(
            output_path = pipeline_output_path,
            inference_entries = entries,
            )

    from grn_code.benchmark_simulated import benchmark_simulated
    benchmark_simulated(
            output_path = pipeline_output_path,
            )

    from grn_code.append_results_with_pipeline import append_results_with_pipeline
    append_results_with_pipeline(
            pipeline_base_path = pipeline_output_path,
            output_base_path = output_base_path,
            )

    from grn_code.compile_results_simulated import compile_results_simulated
    compile_results_simulated(
            output_path = output_base_path,
            )












def append_pickle(data, path):
    from pathlib import Path
    import anton_util
    p = Path(path)
    if p.exists():
        previous_data = anton_util.unpickle_object(path)
        data = previous_data + data
    else:
        p.parent.mkdir(exist_ok=True, parents=True)
    anton_util.pickle_object(data, path)
    anton_util.log_timestamp(f'total data length: {len(data)}')







def inference(
        data_path,
        output_path,
        method_function,
        dataset_filter = None):

    from pathlib import Path
    import anton_util
    import copy
    from grn_code.utilities import make_uuid

    f_name = method_function.__name__

    path = data_path
    data_sources = anton_util.unpickle_object(path)
    # data_sources = [data_sources[3]] # Debug

    n_run = sum(dataset_matches(d['meta'], dataset_filter)
            for d in data_sources)
    anton_util.log_timestamp(
            f'{f_name}: running on {n_run} of {len(data_sources)} datasets, '
            f'filter {dataset_filter}')
    if n_run == 0:
        # The config check at the start should make this impossible. Log
        # and move on, so an unattended run still finishes the other methods.
        anton_util.log_timestamp(
                f'WARNING: {f_name}: filter {dataset_filter} matches no '
                'dataset, skipping the method')
        return

    estimated_networks = []
    for ii, data_source in enumerate(data_sources):
        if not dataset_matches(data_source['meta'], dataset_filter):
            continue
        anton_util.log_timestamp(f'dataset {ii}...')
        anton_util.log_timestamp(f_name)

        try:
            ens = method_function(data=data_source)
            error = None
        except Exception as e:
            error = repr(e)
            anton_util.log_timestamp(
                    f'Error in method {f_name}: {error}')
            ens = {f_name: None}
        # Debug
        # ens = method_function(data=data_source)
        # error = None

        for method_name, estimated_network in ens.items():
            meta = copy.deepcopy(data_source['meta'])
            meta['method'] = method_name
            meta['inference error'] = error
            meta['inference id'] = make_uuid()
            estimated_networks.append({
                'meta': meta,
                'estimated_network': estimated_network,
                })

    Path(output_path).parent.mkdir(exist_ok=True, parents=True)
    anton_util.log_timestamp('Saving...')
    append_pickle(estimated_networks, output_path)










