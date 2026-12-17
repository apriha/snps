"""Class for reading SNPs."""

import warnings

from snps.data import get_empty_snps_dataframe
from snps.exceptions import UnsupportedFormatError
from snps.io.readers import _inspect_format, formats
from snps.io.readers._common import detect_build_from_comments
from snps.io.readers._registry import ParseInput, detect
from snps.io.readers._source import InputSource, can_read
from snps.resources._provider import default_provider


class Reader:
    """Class for reading and parsing raw data / genotype files."""

    def __init__(self, file="", only_detect_source=False, resources=None, rsids=()):
        """Initialize a `Reader`.

        Parameters
        ----------
        file : str, os.PathLike, bytes or binary file object
            file to read, as for ``SNPs``
        only_detect_source : bool
            only detect the source of the data
        resources : ResourceProvider, optional
            provider of the resource data needed to read some formats, such as
            GSA; defaults to the shared :class:`~snps.resources.Resources`
            instance
        rsids : tuple, optional
            rsids to extract if loading a VCF file

        """
        self._file = file
        self._only_detect_source = only_detect_source
        self._resources = resources if resources is not None else default_provider()
        self._rsids = frozenset(rsids)

    def read(self):
        """Read and parse a raw data / genotype file.

        Returns
        -------
        dict
            dict with the following items:

            snps (pandas.DataFrame)
                dataframe of parsed SNPs; may carry a boolean ``phased`` column
                saying whether each SNP is phased
            source (str)
                detected source of SNPs
            phased (bool)
                whether every called genotype is phased
            build (int)
                coordinate build, or 0 if unknown
            build_original (int)
                original build, or 0 if unknown
        """
        d = {
            "snps": get_empty_snps_dataframe(),
            "source": "",
            "phased": False,
            "build": 0,
            "build_original": 0,
        }

        if not can_read(self._file):
            return d
        try:
            input_source = InputSource(self._file)
        except UnsupportedFormatError:
            return d

        with input_source:
            header = input_source.header()
            fmt = detect(header, formats())
            if fmt is not None:
                metadata = _inspect_format(fmt, header, input_source.name)
                if metadata is None:
                    return d

                if not self._only_detect_source:
                    parsed = fmt.parse(
                        ParseInput(input_source, header, self._resources, self._rsids)
                    )
                    if parsed is None:
                        return d
                    d.update(
                        snps=parsed.frame_with_phase(),
                        phased=parsed.phased,
                        build=parsed.build,
                    )

                d["source"] = metadata.source
                if fmt.metadata is not None:
                    d["build"] = metadata.build or 0
                    d["build_original"] = metadata.build_original or d["build"]
                    return d

        if not d["build"]:
            d["build"] = detect_build_from_comments(header.comments) or 0
        d["build_original"] = d["build"]
        return d

    @classmethod
    def read_file(cls, file, only_detect_source, resources, rsids):
        warnings.warn(
            "This method will be removed in a future release.", DeprecationWarning
        )
        r = cls(file, only_detect_source, resources, rsids)
        return r.read()
