
import pandas as pd
import anton_util
from copy import deepcopy


def compile_results_simulated(output_path):
    anton_util.log_timestamp('compiling results...')
    anton_util.log_timestamp('reading data...')

    benchmarks = anton_util.unpickle_object(f'{output_path}/simulated/benchmarks.pkl')

    anton_util.log_timestamp('compiling results...')

    def recursive_flatten_dict(dd):
        flat = {}
        for k, v in dd.items():
            try:
                add = recursive_flatten_dict(v)
                flat.update(add)
            except AttributeError:
                flat[k] = v
        return flat

    benchmark_results = []
    for ii, benchmark in enumerate(benchmarks):
        tmp = {}
        # anton_util.log_timestamp(f'copying')
        # Performance optimisation. Sacrifices f1_scores from outputs
        # in the pickle below, but goes from 20 s to negligible
        # benchmark = deepcopy(benchmark)
        # anton_util.log_timestamp(f'popping')
        try:
            benchmark['data'].pop('f1_scores')
        except AttributeError:
            anton_util.log_timestamp(f'benchmark {ii} data is None, skipping f1_scores pop')
            # Can be None, set by benchmarking when inference error
            # Setting to empty dict, otherwise recursive flattening
            # will produce a 'data': None key, which leads to the
            # data frame below having a column 'data' with NaNs
            benchmark['data'] = {}
        # anton_util.log_timestamp(f'flattening benchmark')
        tmp = recursive_flatten_dict(benchmark)
        # anton_util.log_timestamp(f'the rest')
        benchmark_results.append(tmp)

    output_path = f'{output_path}/simulated/compiled_results'
    df = pd.DataFrame(benchmark_results)
    cs = ['shuffle', 'method', 'pseudo_bulk']
    df = df.sort_values(by = cs)
    df['AUPR ratio'] = df['AUPR'] / df['ERMA']
    df['AUPR gain'] = df['AUPR'] - df['ERMA']

    anton_util.log_timestamp('saving results...')
    anton_util.pickle_object(df, f'{output_path}.pkl')
    # CSV is slow because some columns are objects, like ROC paths
    # drop_cols = ['plot_roc', 'plot_pr']
    # More interables in cells remain. Skipping for now, I never use them
    # try:
    #     df = df.drop(drop_cols, axis = 1)
    # except KeyError:
    #     pass
    # df.to_csv(f'{output_path}.csv')





    CONFIG_write_auroc_and_aupr = False

    if CONFIG_write_auroc_and_aupr:

        anton_util.log_timestamp('plotting rocs and prs...')

        plot_out_dir = f'{output_path}/simulated/plots/roc_and_pr/'
        from pathlib import Path
        Path(plot_out_dir).mkdir(parents=True, exist_ok=True)

        parameters = []
        for benchmark in benchmarks:
            p = deepcopy(benchmark['meta'])
            for k in ['0_fraction', 'any nan', 'inference error']:
                try:
                    p.pop(k)
                except KeyError:
                    pass
            parameters.append(p)
        parameters_flat = [recursive_flatten_dict(p) for p in parameters]


        for ii, (ps, rs) in enumerate(zip(parameters_flat, benchmark_results)):
            for plot_type in ['plot_roc', 'plot_pr']:
                ps['plot_type'] = plot_type
                tag = ' / '.join([f'{k} {v}' for k, v in ps.items()])
                tag = f'plot_type {plot_type} / ' + tag
                filename = f'{output_path}/simulated/plots/roc_and_pr/{tag}.svg'
                Path(filename).parent.mkdir(parents=True, exist_ok=True)
                # Here, the actual savefig command is taking all the time
                # So no reason to optimise anything else
                # anton_util.log_timestamp(f'saving plot')
                try:
                    rs[plot_type].savefig(filename)
                except KeyError:
                    anton_util.log_timestamp(f'benchmark {ii} has no {plot_type}, skipping')
                    continue
                # anton_util.log_timestamp(f'the rest')



    anton_util.log_timestamp('compilation done')


