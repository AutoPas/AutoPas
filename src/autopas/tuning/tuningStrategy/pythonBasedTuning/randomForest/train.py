# @File: train.py
# @Author Abdulkadir Pazar
# @Date 10-08-2024

import os
import argparse
import re
import sys
from datetime import datetime, timedelta

import pandas as pd
from sklearn.model_selection import train_test_split
from sklearn.ensemble import RandomForestClassifier
from sklearn.preprocessing import LabelEncoder
from sklearn.metrics import accuracy_score
from sklearn.multioutput import MultiOutputClassifier
import pickle
import numpy as np

def get_config_columns(tuning_results_df: pd.DataFrame) -> list:
    """
    Get the names of the configuration components from a tuning results DataFrame.

    These are the columns AutoPas writes from Configuration::getCSVHeader(), which the TuningResultLogger places between
    'Iteration' and the tuning time (e.g. 'tuning[ns]'). 

    Args:
        tuning_results_df (pd.DataFrame): A DataFrame loaded from a tuning results CSV.

    Returns:
        list: The ordered names of the configuration components.
    """
    columns = [column.strip() for column in tuning_results_df.columns]
    first = columns.index('Iteration') + 1
    end = next(index for index, column in enumerate(columns) if column.startswith('tuning['))
    return columns[first:end]


def get_consistent_config_columns(tuning_results_df: pd.DataFrame, tuning_results_file: str,
                                  config_columns: list) -> list:
    """
    Get the configuration components of a tuning results file, and check that they are the same as those of the files
    loaded before it. The model predicts one set of components, so all files must share them.

    Args:
        tuning_results_df (pd.DataFrame): A DataFrame loaded from a tuning results CSV.
        tuning_results_file (str): The file the DataFrame was loaded from.
        config_columns (list): The configuration components of the files loaded before, or None for the first file.

    Returns:
        list: The ordered names of the configuration components.

    Raises:
        ValueError: If the file lacks components that the files before it have, or has components that they lack.
    """
    file_config_columns = get_config_columns(tuning_results_df)
    if config_columns is None:
        return file_config_columns
    missing_columns = [column for column in config_columns if column not in file_config_columns]
    extra_columns = [column for column in file_config_columns if column not in config_columns]
    if missing_columns or extra_columns:
        raise ValueError(f"{tuning_results_file} lacks the configuration components {missing_columns} and/or has the extra "
                         f"components {extra_columns}, compared to the tuning results files loaded before it.")
    return config_columns


def build_alg_config(tuning_results_df: pd.DataFrame, config_columns: list) -> pd.Series:
    """
    Build the combined 'alg_config' target label by joining the configuration component columns of a tuning results
    DataFrame, in the order given by config_columns.

    Column names are stripped before lookup so the join is robust to header spacing in the CSV.

    Args:
        tuning_results_df (pd.DataFrame): A DataFrame loaded from a tuning results CSV.
        config_columns (list): The names of the configuration components.

    Returns:
        pd.Series: A Series with the components joined by ';' for each row.
    """
    tuning_results_df.columns = tuning_results_df.columns.str.strip()
    return tuning_results_df[config_columns].astype(str).agg(';'.join, axis=1)


# The time stamp that AutoPas appends to the names of its log files, see utils::Timer::getDateStamp().
TIME_STAMP_REGEX = r'(?P<time_stamp>\d{4}-\d{2}-\d{2}_\d{2}-\d{2}-\d{2})'
TIME_STAMP_FORMAT = '%Y-%m-%d_%H-%M-%S'

# The names of the log files, see LiveInfoLogger and TuningResultLogger. The output suffix may be empty.
LIVE_INFO_FILENAME_REGEX = re.compile(r'AutoPas_liveInfoLogger_(?P<suffix>.*?)' + TIME_STAMP_REGEX + r'\.csv')
TUNING_RESULTS_FILENAME_REGEX = re.compile(
    r'AutoPas_tuningResults_(?P<suffix>.*?)_(?P<interaction_type>pairwise|triwise)_' + TIME_STAMP_REGEX + r'\.csv')

# The largest difference between the time stamps of the live info and the tuning results log of one AutoPas run.
# AutoPas::init() creates both loggers with only the tuning strategies' construction in between, but a second may pass.
MAX_TIME_STAMP_DIFFERENCE = timedelta(seconds=10)


def pair_log_files(directory: str) -> tuple:
    """
    Pair each tuning results log in a directory with the live info log of the same AutoPas run.

    Logs of the same run have the same output suffix, e.g. 'Rank0' in md-flexible, and time stamps that are at most
    MAX_TIME_STAMP_DIFFERENCE apart. A tuning results log is paired with the live info log with the nearest time stamp.
    Logs that cannot be paired are skipped with a warning.

    Underscores at the end of the output suffix are ignored, because AutoPas does not write them consistently. E.g. with
    md-flexible's output suffix 'foo', rank 0 writes 'AutoPas_liveInfoLogger_Rank0_foo_<time stamp>.csv' and
    'AutoPas_tuningResults_Rank0_foo__pairwise_<time stamp>.csv'.

    Args:
        directory (str): The directory containing the logs.

    Returns:
        pairs_pairwise (list): The (live info file, tuning results file) pairs for pairwise interactions.
        pairs_triwise (list): The (live info file, tuning results file) pairs for triwise interactions.
    """
    live_info_logs = []
    tuning_results_logs = []
    for filename in sorted(os.listdir(directory)):
        path = os.path.join(directory, filename)
        if match := LIVE_INFO_FILENAME_REGEX.fullmatch(filename):
            time = datetime.strptime(match['time_stamp'], TIME_STAMP_FORMAT)
            live_info_logs.append((match['suffix'].rstrip('_'), time, path))
        elif match := TUNING_RESULTS_FILENAME_REGEX.fullmatch(filename):
            time = datetime.strptime(match['time_stamp'], TIME_STAMP_FORMAT)
            tuning_results_logs.append((match['suffix'].rstrip('_'), match['interaction_type'], time, path))

    pairs = {'pairwise': [], 'triwise': []}
    paired_live_info_files = set()
    for suffix, interaction_type, time, tuning_results_file in tuning_results_logs:
        candidates = [(abs(live_info_time - time), live_info_file)
                      for live_info_suffix, live_info_time, live_info_file in live_info_logs
                      if live_info_suffix == suffix and abs(live_info_time - time) <= MAX_TIME_STAMP_DIFFERENCE]
        if not candidates:
            print(f"Warning: Found no live info log for {tuning_results_file}, skipping it.")
            continue
        live_info_file = min(candidates)[1]
        pairs[interaction_type].append((live_info_file, tuning_results_file))
        paired_live_info_files.add(live_info_file)

    for _, _, live_info_file in live_info_logs:
        if live_info_file not in paired_live_info_files:
            print(f"Warning: Found no tuning results log for {live_info_file}, skipping it.")

    return pairs['pairwise'], pairs['triwise']


def load_data_from_directory(results_dir: str) -> tuple:
    """
    Load and merge multiple live info and tuning results CSV files assuming leaf folders contain all experiments with
    each folder containing matching live info and tuning result CSV files. Files are paired with pair_log_files.

    Args:
        results_dir (str): The directory containing all experiment CSV files.

    Returns:
        final_merged_df_pairwise (pd.DataFrame): A merged DataFrame containing the combined live info and pairwise tuning results from all files.
        final_merged_df_triwise (pd.DataFrame): A merged DataFrame containing the combined live info and triwise tuning results from all files.
        config_columns (list): The names of the configuration components, which all tuning results files share.
    """
    merged_dfs_pairwise = []
    merged_dfs_triwise = []
    config_columns = None

    # Loop through all leaf folders i.e. the ones in which the csv files are outputted in

    for root, dirs, files in os.walk(results_dir):
        if not dirs:
            csv_file_pairs_pairwise, csv_file_pairs_triwise = pair_log_files(root)

            # Pairwise
            for [live_info_file, tuning_results_file] in csv_file_pairs_pairwise:
                # Load the live info and tuning results
                live_info_df = pd.read_csv(live_info_file)
                tuning_results_df = pd.read_csv(tuning_results_file)

                # Combine the algorithmic configuration into one column
                config_columns = get_consistent_config_columns(tuning_results_df, tuning_results_file, config_columns)
                tuning_results_df['alg_config'] = build_alg_config(tuning_results_df, config_columns)

                # Merge them on 'Iteration' column
                merged_df = pd.merge(live_info_df, tuning_results_df, on='Iteration', how='right')

                # Clean column names
                merged_df.columns = merged_df.columns.str.strip()

                # Append the merged DataFrame to the list
                merged_dfs_pairwise.append(merged_df)

            # Triwise
            for [live_info_file, tuning_results_file] in csv_file_pairs_triwise:
                # Load the live info and tuning results
                live_info_df = pd.read_csv(live_info_file)
                tuning_results_df = pd.read_csv(tuning_results_file)

                # Combine the algorithmic configuration into one column
                config_columns = get_consistent_config_columns(tuning_results_df, tuning_results_file, config_columns)
                tuning_results_df['alg_config'] = build_alg_config(tuning_results_df, config_columns)

                # Merge them on 'Iteration' column
                merged_df = pd.merge(live_info_df, tuning_results_df, on='Iteration', how='right')

                # Clean column names
                merged_df.columns = merged_df.columns.str.strip()

                # Append the merged DataFrame to the list
                merged_dfs_triwise.append(merged_df)

    # Combine all merged DataFrames into one
    if len(merged_dfs_pairwise) > 0:
        print(f"Merging {len(merged_dfs_pairwise)} CSV files for the pairwise training data")
        final_merged_df_pairwise = pd.concat(merged_dfs_pairwise, ignore_index=True)
    else:
        final_merged_df_pairwise = None
    if len(merged_dfs_triwise) > 0:
        final_merged_df_triwise = pd.concat(merged_dfs_triwise, ignore_index=True)
    else:
        final_merged_df_triwise = None

    return final_merged_df_pairwise, final_merged_df_triwise, config_columns


def preprocess_data(merged_df: pd.DataFrame, features: list) -> tuple:
    """
    Preprocess the merged DataFrame for model training.

    This function selects the relevant features from the live info and the algorithm configuration.
    It encodes a categorical target variable using LabelEncoder and splits the merged DataFrame into features (X)
    and the target label (y).

    Args:
        merged_df (pd.DataFrame): The merged DataFrame containing live info and tuning results.
        features (list): List of column names to be used as features.

    Returns:
        X (pd.DataFrame): A DataFrame of feature columns used for training.
        y (pd.DataFrame): A DataFrame of the alg_config target column to be predicted.
        label_encoder (LabelEncoder): A LabelEncoder used for encoding the target variables.
    """
    label_encoder = LabelEncoder()

    merged_df['alg_config'] = label_encoder.fit_transform(merged_df['alg_config'])
    X = merged_df[features]
    y = merged_df['alg_config']
    return X, y, label_encoder


def train_model(X: pd.DataFrame, y: pd.DataFrame, test_size: float, n_estimators: int) -> RandomForestClassifier:
    """
    Train a RandomForestClassifier.

    This function splits the data into training and testing sets and trains a RandomForestClassifier on the training
    data. It evaluates the model by calculating the accuracy on the test data, but be cautious using this result, as
    an incorrect prediction does not matter much if its performance is not much worse than the optimum.

    Args:
        X (pd.DataFrame): The feature set for training the model.
        y (pd.DataFrame): The target set for training the model.
        test_size (float): Fraction of data to be used for testing.
        n_estimators (int): Number of estimators for the RandomForestClassifier.

    Returns:
        RandomForestClassifier: The trained RandomForestClassifier model.
    """
    X_train, X_test, y_train, y_test = train_test_split(X, y, test_size=test_size, random_state=42)
    model = RandomForestClassifier(n_estimators=n_estimators, random_state=42, max_features=1.)
    model.fit(X_train, y_train)

    y_pred = model.predict(X_test)

    accuracy = accuracy_score(y_test, y_pred)
    print(f'Accuracy: {accuracy:.3f}')

    return model


def save_models_and_encoders(pairwise_model: RandomForestClassifier, triwise_model: RandomForestClassifier,
                             pairwise_label_encoder: dict, triwise_label_encoder: dict, features: list,
                             config_columns: list, output_file: str) -> None:
    """
    Save the trained models, LabelEncoder, and feature list to a file.

    This function saves the trained RandomForestClassifier models and LabelEncoders for both pairwise and triwise
    interactions, the list of features used, and the ordered configuration component names used to build the
    prediction labels, as a dictionary in a pickle file so they can be loaded together later for making predictions.

    Args:
        pairwise_model (RandomForestClassifier): The trained RandomForestClassifier model for pairwise interactions.
        triwise_model (RandomForestClassifier): The trained RandomForestClassifier model for triwise interactions.
        pairwise_label_encoder (LabelEncoder): The LabelEncoder used for encoding the target variable (i.e. alg.
        config.).
        triwise_label_encoder (LabelEncoder): The LabelEncoder used for encoding the target variable (i.e. alg.
        config.).
        features (list): The list of feature column names.
        config_columns (list): The names of the configuration components.
        output_file (str): Path to save the model, encoders, and features.
    """
    combined_data = {
        'pairwise_model': pairwise_model,
        'triwise_model': triwise_model,
        'pairwise_label_encoder': pairwise_label_encoder,
        'triwise_label_encoder': triwise_label_encoder,
        'features': features,
        'config_columns': config_columns
    }
    print(combined_data)
    with open(output_file, 'wb') as f:
        pickle.dump(combined_data, f)

def main():
    """
    Main execution function.

    This function loads the live info and tuning result data from directories, preprocesses it, trains the model,
    and saves both the model and label encoder in a single file. It prints completion messages after training and saving.
    """
    parser = argparse.ArgumentParser(description="Train a RandomForestClassifier on merged AutoPas data.")
    parser.add_argument('--results-dir', type=str, required=True, help="Directory containing live info and tuning"
                                                                       " results CSV files.")
    parser.add_argument('--features', type=str, nargs='+',
                        default=['meanParticlesPerCell', 'medianParticlesPerCell', 'maxParticlesPerCell', 'relativeParticlesPerCellStdDev',
                                 'threadCount', 'numCells', 'numEmptyCells', 'skin'],
                        help="List of feature columns for training.")
    parser.add_argument('--test-size', type=float, default=0.1, help="Test set size as a fraction (default: 0.1).")
    parser.add_argument('--n-estimators', type=int, default=100,
                        help="Number of estimators (trees) in the RandomForest (default: 100).")
    parser.add_argument('--output-file', type=str, default='model.pkl', help="Output file to save models and encoders.")
    args = parser.parse_args()

    print("Loading and merging data...")
    merged_df_pairwise, merged_df_triwise, config_columns = load_data_from_directory(args.results_dir)
    if merged_df_pairwise is None and merged_df_triwise is None:
        sys.exit(f"Found no pairs of live info and tuning results logs in {args.results_dir}.")

    if merged_df_pairwise is None:
        print("No tuning results were found for pairwise interactions. Skipping the training of a pairwise model.")
        model_pairwise = None
        label_encoder_pairwise = None
    else:
        print("Preprocessing pairwise data...")
        X, y, label_encoder_pairwise = preprocess_data(merged_df_pairwise, args.features)

        print("Training pairwise model...")
        model_pairwise = train_model(X, y, args.test_size, args.n_estimators)

    if merged_df_triwise is None:
        print("No tuning results were found for triwise interactions. Skipping the training of a triwise model.")
        model_triwise = None
        label_encoder_triwise = None
    else:
        print("Preprocessing triwise data...")
        X, y, label_encoder_triwise = preprocess_data(merged_df_triwise, args.features)

        print("Training triwise model...")
        model_triwise = train_model(X, y, args.test_size, args.n_estimators)


    print(f"Saving models and encoders to {args.output_file}...")
    save_models_and_encoders(model_pairwise, model_triwise, label_encoder_pairwise, label_encoder_triwise, args.features,
                             config_columns, args.output_file)

    print("Model training and saving complete.")


if __name__ == "__main__":
    main()
