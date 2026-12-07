import sys
import random
import os
import zipfile
from numbers import Number
import gzip
import bz2

filename_distribution_comunity_joint = "distribution_{sample_index}.txt"
boolean_states = {
    'yes': True, 'true': True, 'on': True,
    'no': False, 'false': False, 'off': False,
    'y': True, 't': True, 'n': False, 'f': False}
file_extensions_compression = {
    ".zip": "zip",
    # ".7z": "7z",
    ".gz": "gz",
    ".bz2": "bz2",
}
modes = ['r', 'w']
_open = {
    "gz": gzip.open,
    "bz2": bz2.open,
    "zip": zipfile.ZipFile,
    None: open,
}
VALID_MODES = ('replicates', 'timeseries_normal', 'timeseries_lognormal', 'differential')


def get_initial_list(size_of_population, number_of_samples):
    """
        Get initial list with zero initialized

        @attention: Each list in the list contains the distribution value for each sample

        @param size_of_population: Amount of genomes or individuals
        @type size_of_population: int | long
        @param number_of_samples: Number of samples
        @type number_of_samples: int | long

        @return: A list of lists.
        @rtype: list[list[float]]
    """
    assert isinstance(size_of_population, int)
    assert isinstance(number_of_samples, int)
    return [[0.0] * number_of_samples for _ in range(size_of_population)]


def add_initial_log_distribution(list_population, mu, sigma):
    """
        Adding a initial distribution

        @attention: Values for first sample

        @param list_population: Main list for all distributions
        @type : list[list[float]]
        @param mu: Mean
        @type mu: float
        @param sigma: standard deviation
        @type sigma: float

        @return: Nothing
        @rtype: None
    """
    assert isinstance(list_population, list)
    assert isinstance(mu, (float, int))
    assert isinstance(sigma, (float, int))
    for index in range(len(list_population)):
        list_population[index][0] = random.lognormvariate(mu, sigma)


def lt_zero(value):
    """
        Prevent values <= 0

        @param value:
        @type value: float | int | long

        @return: value if > 0, else 0.001
        @rtype: float | int | long
    """
    if value <= 0:
        # > 0 to prevent extinction
        return 0.001
    else:
        return value


def add_replicates(list_population, mu, sigma):
    """
        Adding gaussian noise to the first drawn abundances

        @param list_population: Main list for all distributions
        @type : list[list[float]]
        @param mu: Mean
        @type mu: float
        @param sigma: standard deviation
        @type sigma: float

        @return: Nothing
        @rtype: None
    """
    assert isinstance(list_population, list)
    assert isinstance(mu, (float, int))
    assert isinstance(sigma, (float, int))
    for index_p in range(len(list_population)):
        initial_log_distribution = list_population[index_p][0]
        for index_i in range(len(list_population[index_p]) - 1):
            list_population[index_p][index_i + 1] = lt_zero(initial_log_distribution + random.gauss(mu, sigma))


def add_timeseries_gauss(list_population, mu, sigma):
    """
        Adding gaussian noise sequentially to the previous sample

        @param list_population: Main list for all distributions
        @type : list[list[float]]
        @param mu: Mean
        @type mu: float
        @param sigma: standard deviation
        @type sigma: float

        @return: Nothing
        @rtype: None
    """
    assert isinstance(list_population, list)
    assert isinstance(mu, (float, int))
    assert isinstance(sigma, (float, int))
    for index_p in range(len(list_population)):
        for index_i in range(len(list_population[index_p]) - 1):
            if list_population[index_p][index_i] > 0:
                list_population[index_p][index_i + 1] = lt_zero(list_population[index_p][index_i] + random.gauss(mu, sigma))
            else:
                # extinction
                list_population[index_p][index_i + 1] = 0.0


def add_timeseries_lognorm(list_population, mu, sigma):
    """
        each abundance profile is produced by
        - draw new value from lognorm distribution
        - add old and new value and divide by 2

        @param list_population: Main list for all distributions
        @type : list[list[float]]
        @param mu: Mean
        @type mu: float
        @param sigma: standard deviation
        @type sigma: float

        @return: Nothing
        @rtype: None
    """
    assert isinstance(list_population, list)
    assert isinstance(mu, (float, int))
    assert isinstance(sigma, (float, int))
    for index_p in range(len(list_population)):
        for index_i in range(len(list_population[index_p]) - 1):
            list_population[index_p][index_i + 1] = (list_population[index_p][index_i] + random.lognormvariate(mu, sigma)) / 2


def add_differential(list_population, mu, sigma):
    """
        Abundance is drawn independently from previous lognorm distributions

        @param list_population: Main list for all distributions
        @type : list[list[float]]
        @param mu: Mean
        @type mu: float
        @param sigma: standard deviation
        @type sigma: float

        @return: Nothing
        @rtype: None
    """
    assert isinstance(list_population, list)
    assert isinstance(mu, (float, int))
    assert isinstance(sigma, (float, int))
    for index_p in range(len(list_population)):
        for index_i in range(len(list_population[index_p]) - 1):
            list_population[index_p][index_i + 1] = random.lognormvariate(mu, sigma)


def is_boolean_state(word):
    """
        Test for boolean state

        @param word: A word
        @type word: str | unicode

        @return: True if word is identified as an word equivalent to true or false
        @rtype: bool
    """
    return str(word) in boolean_states


def get_boolean_state(word):
    """
        Get boolean from word

        @param word: A word
        @type word: str | unicode

        @return: True if word is identified as an word equivalent to true
        @rtype: bool
    """
    assert str(word) in boolean_states
    return boolean_states[str(word)]


def random_distribution_to_relative_abundance(list_population, precision=10):
    """
        Replace random distributions with relative abundances

        @param list_population: Main list for all distributions
        @type list_population: list[list[float]]
        @param precision: Number of significant digits kept. Significant digits (not decimals)
            are used so that a small but non-zero abundance is never rounded to exactly 0.
        @type precision: int

        @raises: ValueError if the abundances of a sample sum up to zero
    """
    if not list_population or not list_population[0]:
        return
    number_of_samples = len(list_population[0])
    for index_i in range(number_of_samples):
        total_abundance = 0.0
        for index_p in range(len(list_population)):
            total_abundance += list_population[index_p][index_i]
        if total_abundance <= 0.0:
            raise ValueError("Abundances of sample {} sum up to {}, can not compute relative abundances.".format(index_i, total_abundance))
        for index_p in range(len(list_population)):
            relative = list_population[index_p][index_i] / total_abundance
            list_population[index_p][index_i] = float("{:.{p}g}".format(relative, p=precision))


def get_lists_of_distributions(
        size_of_population, number_of_samples, modus, log_mu, log_sigma, gauss_mu=None, gauss_sigma=None,
        view_distribution=False):
    """
        Get list of distributions of all samples

        @param size_of_population: Amount of genomes or individuals
        @type size_of_population: int
        @param number_of_samples: Number of samples
        @type number_of_samples: int
        @param modus: 'replicates', 'timeseries_normal','timeseries_lognormal', 'differential'
        @type modus: str
        @param log_mu: Mean for log
        @type log_mu: float
        @param log_sigma: standard deviation for log
        @type log_sigma: float
        @param gauss_mu: Mean for gauss
        @type gauss_mu: float
        @param gauss_sigma: standard deviation for gauss
        @type gauss_sigma: float
        @param view_distribution: Print a per sample summary to stderr
        @type view_distribution: bool

        @return: Main list for all distributions
        @rtype: list[list[float]]

        @raises: ValueError for an unknown modus or an empty population / no samples
    """
    assert isinstance(size_of_population, int)
    assert isinstance(number_of_samples, int)
    assert isinstance(modus, str)
    assert isinstance(log_mu, (float, int))
    assert isinstance(log_sigma, (float, int))

    if modus not in VALID_MODES:
        raise ValueError("Unknown mode '{}'. Expected one of: {}.".format(modus, ", ".join(VALID_MODES)))
    if size_of_population < 1:
        raise ValueError("No genomes found, can not compute a distribution.")
    if number_of_samples < 1:
        raise ValueError("Number of samples must be at least 1, but was {}.".format(number_of_samples))

    if gauss_mu is None:
        gauss_mu = 0
    if gauss_sigma is None:
        # TODO: gauss sigma needs proper dependence of log sigma
        gauss_sigma = 3 * log_sigma
    assert isinstance(gauss_mu, (float, int))
    assert isinstance(gauss_sigma, (float, int))

    list_population = get_initial_list(size_of_population, number_of_samples)
    add_initial_log_distribution(list_population, log_mu, log_sigma)

    if modus == 'replicates':
        add_replicates(list_population, gauss_mu, gauss_sigma)
    elif modus == 'timeseries_normal':
        add_timeseries_gauss(list_population, gauss_mu, gauss_sigma)
    elif modus == 'timeseries_lognormal':
        add_timeseries_lognorm(list_population, log_mu, log_sigma)
    elif modus == 'differential':
        add_differential(list_population, log_mu, log_sigma)

    random_distribution_to_relative_abundance(list_population)

    if view_distribution:
        for idx, sample in enumerate(zip(*list_population)):
            print("[Info] Sample {}: min={:.6g}, max={:.6g}, sum={:.6f}".format(idx, min(sample), max(sample), sum(sample)), file=sys.stderr)

    return list_population


def has_unique_columns(list_of_column_names):
    return len(list_of_column_names) == len(set(list_of_column_names))


def get_compression_type(file_path):
    """
    Return compression type assumed by filename

    @param file_path: Path to file
    @type file_path: str | unicode

    @return: compression type, None if no compression
    @rtype: str | None
    """

    assert isinstance(file_path, str)
    filename, extension = os.path.splitext(file_path)

    if extension == ".zip":
        if os.path.exists(file_path) and not zipfile.is_zipfile(file_path):
            return None
        return "zip"

    return file_extensions_compression.get(extension, None)


def validate_number(digit, minimum=None, maximum=None):
    """
        Validate that a variable is a number within a specific range if given.

        @attention: valid minimum <= digit <= maximum

        @param digit: Any number such as int, float, long
        @type digit: Number
        @param minimum: valid minimum <= digit
        @type minimum: Number
        @param maximum: valid digit <= maximum
        @type maximum: Number
        @param zero: If False, 0 is not accepted
        @type zero: bool

        @return: True if digit is valid
        @rtype: bool
    """
    assert isinstance(digit, Number), type(digit)

    if minimum is not None and digit < minimum:
        return False

    if maximum is not None and digit > maximum:
        return False

    return True


def openy(file_path, mode='r', compresslevel=5, compression_type=None):
    """
    Open a file for reading or writing

    @attention: When compression_type is None, the type is guessed from the file extension.
    @attention: "gz", "bz2" and uncompressed files are opened in TEXT mode.
        "zip" returns a zipfile.ZipFile (an archive), not a file object. Use its open()/writestr() methods.

    @param file_path: Path to file
    @type file_path: str | unicode
    @param mode: mode a file is opened with. 'r' or 'w'
    @type mode: str | unicode
    @param compresslevel: Higher level is slower but likely smaller. 0-9.
    @type compresslevel: int
    @param compression_type: "zip", "gz", "bz2",
    @type compression_type: str | unicode

    @return: Return a text file object, or a ZipFile for "zip"
    @rtype: file | zipfile.ZipFile
    """
    assert mode in modes, "Unsupported mode '{}'.".format(mode)
    if compression_type is None:
        compression_type = get_compression_type(file_path)

    if compression_type not in _open:
        raise ValueError("Unsupported compression type '{}'.".format(compression_type))

    if compression_type == "zip":
        if mode == 'r':
            return zipfile.ZipFile(file_path, mode='r')
        assert validate_number(compresslevel, minimum=0, maximum=9)
        return zipfile.ZipFile(file_path, mode='w', compression=zipfile.ZIP_DEFLATED, compresslevel=compresslevel)

    text_mode = mode + 't'
    if compression_type in ("gz", "bz2"):
        if mode == 'r':
            return _open[compression_type](file_path, mode=text_mode)
        minimum = 1 if compression_type == "bz2" else 0
        assert validate_number(compresslevel, minimum=minimum, maximum=9)
        return _open[compression_type](file_path, mode=text_mode, compresslevel=compresslevel)

    # compression_type is None
    return open(file_path, mode=mode)


def read(file_path, separator=None, column_names=False, comment_line=None):
    """
        Reading comma or tab separated values in a file as table

        @param file_path: path to file to be opened
        @type file_path: str | unicode
        @param separator: default character assumed to separate values in a file
        @type separator: str | unicode
        @param column_names: True if the first line holds the column names
        @type column_names: bool
        @param comment_line: character or list of character indication comment lines
        @type comment_line: str | unicode | list[str|unicode]

        @return: Table mapping column name (or column index if column_names is False) to the list of its values
        @rtype: dict[str | int, list[str]]

        @raises: ValueError if a row has a different number of values than the first row / the header
    """
    if comment_line is None:
        comment_line = ['#']
    elif isinstance(comment_line, str):
        comment_line = [comment_line]

    if separator is None:
        separator = "\t"

    assert isinstance(file_path, str)
    assert isinstance(separator, str)
    assert isinstance(comment_line, list)
    assert isinstance(column_names, bool)

    comment_prefixes = tuple(comment_line)
    meta_table = {}
    keys = None  # column keys, known after the header / first data row
    row_count = 0

    with open(file_path, 'r') as file_handler:
        for line in file_handler:
            row_count += 1
            row = line.rstrip('\n').rstrip('\r')
            if len(row) == 0 or row.startswith(comment_prefixes):
                continue
            row_cells = row.split(separator)

            if keys is None:
                if column_names:
                    if not has_unique_columns(row_cells):
                        raise ValueError("Column names must be unique!")
                    keys = row_cells
                    for key in keys:
                        meta_table[key] = []
                    continue

                # No header: the first data row defines the columns.
                keys = list(range(len(row_cells)))
                for key in keys:
                    meta_table[key] = []
            elif len(keys) != len(row_cells):
                raise ValueError("Format error. Bad number of values in line {}".format(row_count))

            for key, value in zip(keys, row_cells):
                meta_table[key].append(value)

    return meta_table


def has_column(meta_table, column_name):
    """
        Get index of value in a column

        @param column_name: column name
        @type column_name: int | long | str | unicode

        @return: True if column available
        @rtype: bool
    """

    assert isinstance(column_name, (str, int))

    if column_name in meta_table:
        return True
    else:
        return False


def get_map(metadata_table, key_column_name, value_column_name, unique_key=True):
    """
        Keep rows at key values of a column

        @param key_column_name: Column name
        @type key_column_name: str | unicode | int | long
        @param value_column_name: Column name
        @type value_column_name: str | unicode | int | long

        @return: map
        @rtype: dict[str|unicode, str|unicode]

        @raises: KeyError
    """

    assert isinstance(key_column_name, (str, int))
    assert isinstance(value_column_name, (str, int))
    assert has_column(metadata_table, key_column_name), "Column '{}' not found!".format(key_column_name)
    assert has_column(metadata_table, value_column_name), "Column '{}' not found!".format(value_column_name)

    if key_column_name not in metadata_table:
        return None
    if value_column_name not in metadata_table:
        return None
    new_map = {}
    if len(metadata_table) < 2:
        return new_map
    row_keys = metadata_table[key_column_name]
    row_values = metadata_table[value_column_name]
    for index, key in enumerate(row_keys):
        if unique_key and key in new_map:
            msg = "Key column is not unique! Key: '{}'".format(key)
            raise KeyError(msg)
        new_map[key] = row_values[index]
    return new_map


def get_genome_id_to_path_map(file_path_of_file_mapping_genome_id_to_paths):
    """
    Get a dictionary mapping genome id to the path of their genome

    @param file_path_of_file_mapping_genome_id_to_paths: File path to file with format 'id \t path'
    @type file_path_of_file_mapping_genome_id_to_paths: str | unicode

    @return: genome ids mapped to their gnome file path
    @rtype: dict[str|unicode, str|unicode]
    """
    genome_id_to_path_map = {}
    metadat_table = read(file_path_of_file_mapping_genome_id_to_paths)

    if metadat_table:
        genome_id_to_path_map = get_map(metadat_table, 0, 1, unique_key=True)
    return genome_id_to_path_map


def write_distribution_file(stream_out, genome_id_to_abundance, sample_index):
    """
    Write abundance file for each sample

    @param stream_out: Output stream
    @type stream_out: file | FileIO | StringIO
    @param genome_id_to_abundance: Drawn distribution for each genome id
    @type genome_id_to_abundance: dict[str|unicode, list[float]]
    @param sample_index: Index of the sample to write (0-based)
    @type sample_index: int
    """

    for genome_id, abundances in genome_id_to_abundance.items():
        distribution = abundances[sample_index]
        stream_out.write("{id}\t{distr}\n".format(id=genome_id, distr=distribution))


def str_to_bool(s, name='flag'):
    value = str(s).strip().lower()
    if value in ('true', '1', 'yes', 'y'):
        return True
    elif value in ('false', '0', 'no', 'n'):
        return False
    else:
        raise ValueError("'{}' must be a boolean value such as true/false, but was '{}'.".format(name, s))


def get_distribution_file_paths(directory, number_of_samples):
    """
        Generate file paths for each sample

        @param directory: Output directory
        @type directory: str | unicode
        @param number_of_samples: Number of samples
        @type number_of_samples: int | long

        @return: list of file paths
        @rtype: list[str | unicode]
    """
    file_path = os.path.join(directory, "distribution_{sample_index}.txt")
    return [file_path.format(sample_index=sample_index) for sample_index in range(number_of_samples)]


# TODO mehrere communities
# main method and entry point of this script
def main():
    number_of_samples = int(sys.argv[1])
    file_path_of_drawn_genome_location = sys.argv[2]
    mode = sys.argv[3]
    log_mu = float(sys.argv[4])
    log_sigma = float(sys.argv[5])
    gauss_mu = float(sys.argv[6])
    gauss_sigma = float(sys.argv[7])
    verbose = str_to_bool(sys.argv[8], name='verbose')
    seed = sys.argv[9] if len(sys.argv) > 9 else None

    if seed is not None and str(seed).strip().lower() != 'none':
        random.seed(int(seed))

    genome_id_to_path_map = get_genome_id_to_path_map(file_path_of_drawn_genome_location)
    if not genome_id_to_path_map:
        raise ValueError("No genomes found in '{}'.".format(file_path_of_drawn_genome_location))

    list_of_drawn_genome_id = list(genome_id_to_path_map.keys())

    directory_out_distributions = "./"
    list_of_file_paths_distribution = get_distribution_file_paths(
        directory_out_distributions, number_of_samples)

    list_of_distributions = get_lists_of_distributions(
        size_of_population=len(list_of_drawn_genome_id),
        number_of_samples=number_of_samples,
        modus=mode,
        log_mu=log_mu, log_sigma=log_sigma,
        gauss_mu=gauss_mu, gauss_sigma=gauss_sigma,
        view_distribution=verbose
    )

    assert len(list_of_drawn_genome_id) == len(list_of_distributions)
    genome_id_to_distributions = dict(zip(list_of_drawn_genome_id, list_of_distributions))

    for sample_index, file_path_distribution in enumerate(list_of_file_paths_distribution):
        with open(file_path_distribution, 'w') as stream_out:
            write_distribution_file(stream_out=stream_out, genome_id_to_abundance=genome_id_to_distributions, sample_index=sample_index)


if __name__ == "__main__":
    main()