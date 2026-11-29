
import numpy as np
from pathlib import Path
import anton_util
from grn_code import functions



def update_datasets(
        datasets,
        update_function,
        function_options,
        function_kwargs = {},
        ):
    '''
    Consumes the input list (it is empty afterwards), so the old and new
    lists are never both fully in memory.
    '''
    from copy import deepcopy
    anton_util.log_timestamp(f'{update_function}...')
    updated = []
    ii = -1
    while datasets:
        ii += 1
        dataset = datasets.pop(0)
        function_kwargs['index'] = ii
        original_dataset = deepcopy(dataset)
        anton_util.log_timestamp(f'dataset {ii}...')
        for option in function_options:
            # In case the update function modifies in place
            dataset = deepcopy(original_dataset)
            anton_util.log_timestamp(f'{option}...')
            updated.append(update_function(dataset, option, **function_kwargs))
    return updated




#### Preprocessing options: one grid (dict) or a list of grids ####
#
# Each grid is a dict {option: [values]} and expands to its cartesian
# product. A list of grids runs each product and takes the union, as in
# scikit-learn's ParameterGrid. Use it to avoid crossing options that only
# make sense for some data, e.g. bulk-only options with single cells.

# Option keys, in the order the steps run
OPTION_KEYS = (
        'shuffle',
        'cell normalised',
        'pseudo_bulk',
        'read normalised',
        'transform 1',
        'transform 2',
        'compute differences',
        )

# Meta data label each option writes, where it differs from the option key
META_LABELS = {'compute differences': 'control_delta'}


def meta_label(option_key):
    return META_LABELS.get(option_key, option_key)


def as_grids(preprocessing_options):
    '''A single dict becomes a one-grid list. Raises on missing or unknown
    option keys, and on option values that are not non-empty lists.'''
    if isinstance(preprocessing_options, dict):
        grids = [preprocessing_options]
    elif isinstance(preprocessing_options, list):
        grids = preprocessing_options
    else:
        raise TypeError(
                'preprocessing_options must be a dict or a list of dicts, '
                f'got {type(preprocessing_options).__name__}')
    if not grids:
        raise ValueError('preprocessing_options: empty list of grids')
    for ii, grid in enumerate(grids):
        keys = set(grid)
        missing = set(OPTION_KEYS) - keys
        unknown = keys - set(OPTION_KEYS)
        if missing or unknown:
            raise ValueError(
                    f'preprocessing grid {ii}: missing keys {sorted(missing)}, '
                    f'unknown keys {sorted(unknown)}')
        for key, values in grid.items():
            if not isinstance(values, list) or not values:
                raise ValueError(
                        f'preprocessing grid {ii}: {key!r} must be a '
                        f'non-empty list, got {values!r}')
    return grids


def _strict(value):
    # Keep False, 0 and 0.0 (and True, 1) apart when comparing combinations
    return (type(value).__name__, value)


def expand_combinations(preprocessing_options):
    '''
    All option combinations, as dicts {option key: value}, grid by grid.
    Raises if a combination appears more than once, within or across grids.
    Call it before running anything, to catch config mistakes early.
    '''
    import itertools
    grids = as_grids(preprocessing_options)
    combinations = []
    seen = {}
    duplicates = []
    for ii, grid in enumerate(grids):
        for values in itertools.product(*(grid[k] for k in OPTION_KEYS)):
            combination = dict(zip(OPTION_KEYS, values))
            key = tuple(_strict(v) for v in values)
            if key in seen:
                duplicates.append((seen[key], ii, combination))
            else:
                seen[key] = ii
            combinations.append(combination)
    if duplicates:
        lines = '\n'.join(f'  grids {a} and {b}: {c}' for a, b, c in duplicates)
        raise ValueError(f'Duplicate preprocessing combinations:\n{lines}')
    return combinations




def find_variable_columns(Y):
    stds = Y.std(axis=0)
    means = Y.abs().mean(axis=0)
    atol = 1e-10
    rtol = 1e-3
    valid_cols = stds > (atol + rtol * means)
    return valid_cols


def find_flat_datasets(datasets):
    flat_datasets = [
            not find_variable_columns(dataset['Y']).all() 
            for dataset in datasets]
    return flat_datasets




def main(output_path, preprocessing_options):

    output_path.mkdir(parents = True, exist_ok = True)
    outfile = Path(output_path / 'preprocessed_data.pkl')

    anton_util.log_timestamp('preprocessing...')
    anton_util.log_timestamp('reading...')

    # # Debug
    # if outfile.exists():
    #     anton_util.log_timestamp('Debug: reading back already preprocessed data...')
    #     datasets = anton_util.unpickle_object(outfile)
    #     anton_util.log_timestamp('Debug: embedding ipython session')
    #     from IPython import embed; embed(colors = 'Linux')
    #     import sys; sys.exit(0)

    datasets = anton_util.unpickle_object(output_path / 'simulations.pkl')


    # datasets = datasets[:1]  # Debug
    # print(type(datasets))
    #
    # # Subset data for debugging
    # for dataset in datasets:
    #     dataset['Y'] = dataset['Y'].iloc[:, :10]
    #     dataset['A'] = dataset['A'].iloc[:10, :10]
    #
    # Custom subset for debugging
    # iis = [0, 5, -2, -1]
    # iis = [0, -1]
    # datasets = [datasets[ii] for ii in iis]


    functions.record_dropout_fractions(datasets, 'before_filtering')

    aa = []
    for dd in datasets:
        aa.append(float(find_variable_columns(dd['Y']).sum()))
    number_of_variable_genes_before_filtering = aa

    datasets = update_datasets(
            datasets = datasets,
            update_function = functions.scanpy_preprocess,
            function_options = [None],
            )

    functions.record_dropout_fractions(datasets, 'after_filtering')

    # Each grid runs on its own copy of the data; the last one consumes the
    # original, so a single grid costs no extra memory.
    from copy import deepcopy
    grids = as_grids(preprocessing_options)
    expand_combinations(grids)  # raises on duplicates
    processed = []
    flat_datasets_1 = []
    for ii, grid in enumerate(grids):
        anton_util.log_timestamp(f'preprocessing grid {ii}: {grid}')
        last = ii == len(grids) - 1
        grid_datasets, flat = apply_option_steps(
                datasets if last else deepcopy(datasets), grid)
        processed.extend(grid_datasets)
        flat_datasets_1.extend(flat)
    datasets = processed

    finish_preprocessing(
            datasets = datasets,
            output_path = output_path,
            flat_datasets_1 = flat_datasets_1,
            number_of_variable_genes_before_filtering
                = number_of_variable_genes_before_filtering,
            )




def apply_option_steps(datasets, preprocessing_options):
    '''The configurable steps, crossing every option in one grid.
    Returns the datasets and, per dataset, whether it had flat genes before
    control differences.'''

    datasets = update_datasets(
            datasets = datasets,
            update_function = functions.shuffle_y,
            function_options = preprocessing_options['shuffle'],
            )



    function_kwargs = {'meta_data_label': 'cell normalised'}
    anton_util.log_timestamp(f'{function_kwargs = }')
    datasets = update_datasets(
            datasets = datasets,
            update_function = functions.normalise,
            function_options = preprocessing_options['cell normalised'],
            function_kwargs = function_kwargs,
            )



    datasets = update_datasets(
            datasets = datasets,
            update_function = functions.bin_bulk,
            function_options = preprocessing_options['pseudo_bulk'],
            function_kwargs = {'terse' : True},
            )




    function_kwargs = {'meta_data_label': 'read normalised'}
    anton_util.log_timestamp(f'{function_kwargs = }')
    datasets = update_datasets(
            datasets = datasets,
            update_function = functions.normalise,
            function_options = preprocessing_options['read normalised'],
            function_kwargs = function_kwargs,
            )


    function_kwargs = {'meta_data_label': 'transform 1'}
    anton_util.log_timestamp(f'{function_kwargs = }')
    datasets = update_datasets(
        datasets = datasets,
        update_function = functions.transform,
        function_options = preprocessing_options['transform 1'],
        function_kwargs = function_kwargs,
        )


    # zscores are often calculated after log1p, not instead of, so
    # separate those steps. Can reuse the transform function though.
    function_kwargs = {'meta_data_label': 'transform 2'}
    anton_util.log_timestamp(f'{function_kwargs = }')
    datasets = update_datasets(
        datasets = datasets,
        update_function = functions.transform,
        function_options = preprocessing_options['transform 2'],
        function_kwargs = function_kwargs,
        )


    # Checking before control deltas, since I know they can sometimes
    # introduce 0 stds. If 0 stds before that, something is unexpected and
    # I want to know.
    flat_datasets_1 = find_flat_datasets(datasets)

    datasets = update_datasets(
        datasets = datasets,
        update_function = functions.compute_differences, 
        function_options = preprocessing_options['compute differences'],
        )

    return datasets, flat_datasets_1




def finish_preprocessing(
        datasets,
        output_path,
        flat_datasets_1,
        number_of_variable_genes_before_filtering,
        ):
    '''Gene filtering, P, ids, saving and sanity checks, on all grids'''
    outfile = Path(output_path / 'preprocessed_data.pkl')

    for dataset in datasets:
        Y = dataset['Y']
        shape = Y.shape
        # Removing genes might orphan some perturbations, and removing
        # those perturbations might make additional genes flat,
        # so iterate on the filtering until it stabilises
        while True:

            cols = find_variable_columns(Y)
            Y = Y.loc[:, cols]

            perturbation_set = set(Y.index)
            genes_in_perturbation_set = []
            for g in Y.columns:
                genes_in_perturbation_set.append(g in perturbation_set)
            Y = Y.loc[:, genes_in_perturbation_set]

            gene_set = set(list(Y.columns) + ['control'])
            perturbations_in_geneset = []
            for g in Y.index:
                perturbations_in_geneset.append(g in gene_set)
            Y = Y.loc[perturbations_in_geneset, :]

            if Y.shape == shape:
                break
            shape = Y.shape
        dataset['Y'] = Y


    anton_util.log_timestamp('extracting P...')
    for ii, dataset in enumerate(datasets):
        anton_util.log_timestamp(f'dataset {ii}...')
        dataset['P'] = functions.get_P(dataset['Y'])


    from grn_code.utilities import make_uuid
    for dataset in datasets:
        dataset['meta']['dataset id'] = make_uuid()


    anton_util.log_timestamp('saving...')
    anton_util.pickle_object(datasets, outfile)





    ###### A few sanity checks on pre processed data #########
    # Doing this after saving, so that data remains for inspection if crash.

    anton_util.log_timestamp('diagnostics...')

    for ii, dataset in enumerate(datasets):
        Y = dataset['Y']
        P = dataset['P']
        assert(Y.shape == P.shape)
        assert(all(Y.index == P.index))
        assert(all(Y.columns == P.columns))
        genes = set(Y.columns)
        perturbations = set(Y.index)
        assert(genes <= perturbations)
        assert(perturbations <= genes | {'control'})
        # We can have control cells, which makes 0 rows of P.
        # But we should not have 0 columns of P.
        # Hence just checking row sums
        assert(all(np.abs(P).sum(axis = 0) > 0))
        for axis in [0, 1]:
            assert(all(np.abs(Y).sum(axis = axis) > 0))


    # # Debug
    # from IPython import embed; embed(colors = 'Linux')

    def throw_if_any_nan_or_inf(datasets):
        import numpy as np
        for dataset in datasets:
            Y = dataset['Y']
            if np.any(np.isnan(Y)):
                raise ValueError('NaN found in Y')
            if np.any(np.isinf(Y)):
                raise ValueError('inf found in Y')

    throw_if_any_nan_or_inf(datasets)

    flat_datasets = find_flat_datasets(datasets)
    if any(np.array(flat_datasets)):
        raise ValueError('flat datasets found after filtering')

    aa = []
    for dd in datasets:
        aa.append(float(find_variable_columns(dd['Y']).sum()))
    number_of_variable_genes_after_filtering = aa

    print(f'{number_of_variable_genes_before_filtering = }')
    if any(np.array(flat_datasets_1)):
        print('0 stds found between filterings')
    print(f'{number_of_variable_genes_after_filtering = }')

    # Just for interactive debugging, otherwise not used
    metas = [d['meta'] for d in datasets]
    for meta in metas:
        for k, v in meta['dataset_parameters'].items():
            meta[k] = v
        meta.pop('dataset_parameters')
    import pandas as pd
    df = pd.DataFrame(metas)

    for dataset in datasets:
        Y = dataset['Y']
        gene_set = set(list(Y.columns) + ['control'])
        perturbations_in_geneset = []
        for g in Y.index:
            perturbations_in_geneset.append(g in gene_set)
        if not all(perturbations_in_geneset):
            raise ValueError('Not all perturbations in gene set')

    for dataset in datasets:
        Y = dataset['Y']
        P = dataset['P']
        perturbed = (P != 0).any(axis = 1)
        assert(all(Y.index[~perturbed] == 'control'))

    def plot_counts(array):
        from collections  import Counter
        tmp = sorted(Counter(array).items())
        rows, counts = zip(*tmp)
        import matplotlib.pyplot as plt
        fig = plt.figure()
        plt.plot(rows, counts)
        return fig

    cols = [d['Y'].shape[1] for d in datasets]
    rows = [d['Y'].shape[0] for d in datasets]
    plot_dir = Path(f'{output_path}/unsorted/')
    plot_dir.mkdir(parents = True, exist_ok = True)
    for name, var in zip(['observations', 'genes'], [rows, cols]):
        fig = plot_counts(var)
        fig.savefig(f'{output_path}/unsorted/dataset_counts_against_number_of_{name}.png')


    anton_util.log_timestamp('preprocessing done!')


