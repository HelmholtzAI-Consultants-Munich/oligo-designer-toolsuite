import os
import re
import subprocess
from pathlib import Path
from typing import ClassVar

from typing_extensions import override

from oligo_designer_toolsuite._constants import _TYPES_FILE, _TYPES_FILE_SEQ
from oligo_designer_toolsuite._exceptions import ConfigurationError
from oligo_designer_toolsuite.genomic_database_downloader._genomic_database_downloader_base import (
    GenomicDatabaseConfigConstantsBase,
    GenomicDatabaseDownloaderBase,
    GenomicEntity,
    GenomicEntityContext,
    RemoteInfo,
)


class GenomicDataBaseConfigConstantsEnsembl(GenomicDatabaseConfigConstantsBase):
    name: ClassVar[str] = "ensembl"
    host: ClassVar[str] = "ftp.ensembl.org"
    base_path: ClassVar[str] = "/pub"
    checksums_filename: ClassVar[str] = "CHECKSUMS"


class GenomicDatabaseDownloaderEnsembl(GenomicDatabaseDownloaderBase[GenomicEntity]):
    """
    A class for downloading genomic data from the Ensembl FTP server.

    The `GenomicDatabaseDownloaderEnsembl` class is designed to facilitate the retrieval of genomic data, such as GFF, GTF, and FASTA files,
    for a specific species and annotation release from the Ensembl FTP server. The class handles the construction of FTP paths and file names,
    and manages the download and decompression of files.


    :param dir_output: Local cache directory used for downloaded files.
    :type dir_output: str
    """

    """A genomic database to interface with Ensembl."""

    name: ClassVar[str] = GenomicDataBaseConfigConstantsEnsembl.name
    host: ClassVar[str] = GenomicDataBaseConfigConstantsEnsembl.host
    base_path: ClassVar[str] = GenomicDataBaseConfigConstantsEnsembl.base_path
    checksums_filename: ClassVar[str] = GenomicDataBaseConfigConstantsEnsembl.checksums_filename

    def __init__(self, dir_output: str) -> None:
        """Constructor for the  the GenomicDatabaseDownloaderEnsembl class."""
        super().__init__(Path(dir_output))
        self.assembly_name_placeholder = "[^\\.]*"

        self.file_type_folder = {"gff": "gff3", "gtf": "gtf", "fasta": "fasta"}

        self.file_type_ending = {
            "gff": "gff3.gz",
            "gtf": "gtf.gz",
            "fasta": "dna_sm.primary_assembly.fa.gz",  # soft-masked version of the genome
        }

    @override
    def _matches_checksum(self, file_path: Path, expected_checksum: str) -> bool:
        """
        Check whether a file matches the checksum from the Ensembl CHECKSUMS file.

        The checksum type used by Ensembl is a 16-bit BSD checksum. There does not seem to be a
        neater Python implementation for this than simply calling the `sum` command

        :param file_path: Path to the local file.
        :type file_path: pathlib.Path
        :param expected_checksum: Expected checksum value.
        :type expected_checksum: str
        :return: True if the checksum matches, otherwise False.
        :rtype: bool
        """
        try:
            result = subprocess.run(["sum", file_path], capture_output=True, check=True, text=True)
            computed_checksum = result.stdout.split(maxsplit=1)[0]
            return computed_checksum == expected_checksum
        except subprocess.CalledProcessError:
            return False

    @override
    def _get_entity_context(
        self, entity: GenomicEntity, files: list[_TYPES_FILE], sequence_nature: _TYPES_FILE_SEQ
    ) -> GenomicEntityContext:
        """
        Retrieve context for a genomic entity.

        :param entity: Genomic entity to resolve.
        :type entity: GenomicEntity
        :param files: Requested file types.
        :type files: list[_TYPES_FILE]
        :param sequence_nature: Requested sequence nature.
        :type sequence_nature: _TYPES_FILE_SEQ
        :return: Resolved context for downloading the entity.
        :rtype: GenomicEntityContext
        """

        # resolve current to actual release
        annotation_release = self._get_annotation_release(entity.release)

        # Resolve filenames, remote directories and assembly
        remote_file_infos: dict[_TYPES_FILE, RemoteInfo] = {}
        for file_type in files:
            file_type_remote_dir, file_type_remote_filename = self._get_params(
                file_type, sequence_nature, entity.species, annotation_release
            )
            remote_file_infos[file_type] = RemoteInfo(file_type_remote_dir, file_type_remote_filename)

        genome_assembly = self._get_genome_assembly_name(
            remote_file_infos, annotation_release, entity.species
        )

        return GenomicEntityContext(
            remote_file_infos,
            annotation_release,
            genome_assembly,
            accession=None,
        )

    def _get_annotation_release(self, annotation_release: str) -> str:
        """
        Constructs the FTP directory path and file name based on the file type and sequence nature.

        :param annotation_release: The user set annotation release, which is either a number or 'current'
        :type annotation_release: str
        :return: The annotation release that can be downloaded from Ensembl.
        :rtype: str
        """
        if annotation_release == "current":
            file_version = self.ftp_util.download(
                "pub",
                "VERSION",
            )
            with open(file_version, "r") as handle:
                annotation_release = handle.readline().strip()
            os.remove(file_version)

        return annotation_release

    def _get_params(
        self, file_type: _TYPES_FILE, sequence_nature: _TYPES_FILE_SEQ, species: str, annotation_release: str
    ) -> tuple[str, str]:
        """
        Resolve FTP directory and filename for a requested file.

        :param file_type: Requested file type.
        :type file_type: _TYPES_FILE
        :param sequence_nature: Requested sequence nature.
        :type sequence_nature: _TYPES_FILE_SEQ
        :param species: Species name.
        :type species: str
        :param annotation_release: Ensembl release.
        :type annotation_release: str
        :return: FTP directory and filename.
        :rtype: tuple[str, str]
        """

        if file_type == "fasta":
            return self._get_fasta_params(sequence_nature, species, annotation_release)
        else:
            return self._get_gtf_or_gff_params(species, annotation_release, file_type)

    def _get_release_folder(self, annotation_release: str) -> str:
        return f"pub/release-{annotation_release}"

    def _get_fasta_params(
        self, sequence_nature: _TYPES_FILE_SEQ, species: str, annotation_release: str
    ) -> tuple[str, str]:
        """
        Resolve FTP location for a FASTA file.

        :param sequence_nature: Requested sequence nature.
        :type sequence_nature: _TYPES_FILE_SEQ
        :param species: Species name.
        :type species: str
        :param annotation_release: Ensembl release.
        :type annotation_release: str
        :return: FTP directory and filename.
        :rtype: tuple[str, str]
        """

        ftp_directory = f"{self._get_release_folder(annotation_release)}/{self.file_type_folder['fasta']}/{species}/{sequence_nature}/"
        if sequence_nature == "dna":
            ftp_file = (
                f"{species.capitalize()}.{self.assembly_name_placeholder}.{self.file_type_ending['fasta']}"
            )
        else:
            ftp_file = f"{species.capitalize()}.{self.assembly_name_placeholder}.{sequence_nature}.fa.gz"

        return ftp_directory, self.ftp_util.get_exact_filename(ftp_directory, ftp_file)

    def _get_gtf_or_gff_params(
        self, species: str, annotation_release: str, file_type: _TYPES_FILE
    ) -> tuple[str, str]:
        """
        Resolve FTP location for a GTF or GFF file.

        :param species: Species name.
        :type species: str
        :param annotation_release: Ensembl release.
        :type annotation_release: str
        :param file_type: Requested annotation file type.
        :type file_type: _TYPES_FILE
        :return: FTP directory and filename.
        :rtype: tuple[str, str]
        """

        ftp_directory = f"pub/release-{annotation_release}/{self.file_type_folder[file_type]}/{species}/"
        ftp_file = f"{species.capitalize()}.{self.assembly_name_placeholder}.{annotation_release}.{self.file_type_ending[file_type]}"

        return ftp_directory, self.ftp_util.get_exact_filename(ftp_directory, ftp_file)

    def _parse_assembly_from_filename(self, file_name: str) -> str | None:
        """
        Parse a genome assembly identifier from an Ensembl filename.

        Annotation file name examples:
            - Homo_sapiens.GRCh38.116.gtf.gz -> GRCh38
            - Acanthochromis_polyacanthus.ASM210954v1.116.gtf.gz -> ASM210954v1

        Sequence file name examples:
            - Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz -> GRCh38
            - Acanthochromis_polyacanthus.ASM210954v1.dna.toplevel.fa.gz -> ASM210954v1

        :param file_name: Filename to inspect.
        :type file_name: str
        :return: Parsed assembly identifier or ``None`` if none could be determined.
        :rtype: str | None
        """

        match = re.search("\\.([^\\.]*)\\.", file_name)
        return match.group().replace(".", "") if match is not None else None

    def _parse_genome_assembly_name_from_file_names(
        self, remote_file_infos: dict[_TYPES_FILE, RemoteInfo]
    ) -> str:
        """
        Determine the genome assembly name from resolved remote files.

        FASTA files are preferred over GTF and GFF files.

        :param remote_file_infos: Mapping of file types to remote file metadata.
        :type remote_file_infos: dict[_TYPES_FILE, RemoteInfo]
        :return: Genome assembly identifier.
        :rtype: str
        """
        # Prefer assembly parsed from sequence; assembly parsed from annotation as fallback
        file_type_priority: list[_TYPES_FILE] = ["fasta", "gtf", "gff"]

        for file_type in file_type_priority:
            remote_file_info = remote_file_infos.get(file_type)
            if remote_file_info is None:
                continue
            assembly_from_annotation = self._parse_assembly_from_filename(remote_file_infos[file_type].name)
            if assembly_from_annotation is not None:
                return assembly_from_annotation

        raise ConfigurationError(
            f"Could not resolve assembly metadata from files {remote_file_infos} on Ensembl FTP."
        )

    def _parse_genome_assembly_name_from_summary_file(self, annotation_release: str, species: str) -> str:
        """
        Determine the genome assembly name from the `species_EnsemblVertebrates.txt` included in Ensembl releases >= 96.

        :param annotation_release: The annotation release of the requested genomic entity
        :type annotation_release: str
        :param species: The species the assembly name should belong to.
        :type species: str
        :return: Genome assembly identifier.
        :rtype: str
        """

        base_dir = self._get_release_folder(annotation_release)
        summary_file = self._download_and_process(base_dir, "species_EnsemblVertebrates.txt", None)

        with open(summary_file) as f:

            for line in f:
                line_splitted = line.split("\t")

                if len(line_splitted) <= 4:
                    continue

                if line_splitted[1].lower() == species.lower():
                    return line_splitted[4].strip()

        raise ConfigurationError(
            f"Could not resolve assembly metadata for annotation release {annotation_release} and species {species} on Ensembl FTP."
        )

    def _get_genome_assembly_name(
        self, remote_file_infos: dict[_TYPES_FILE, RemoteInfo], annotation_release: str, species: str
    ) -> str:
        """
        Determine the genome assembly name.

        Since annotation release 96 the `species_EnsemblVertebrates.txt` file is available which is used to find the genome assembly of a species.
        For annotation releases pre 96, the file name parsing approach is used.

        This leads to a small inconvenience, since the assembly parsed from the summary file is more specific e.g. returns `GRCh38.p13` instead of
        `GRCh38` for release 108.

        :param remote_file_infos: Mapping of file types to remote file metadata.
        :type remote_file_infos: dict[_TYPES_FILE, RemoteInfo]
        :param annotation_release: The annotation release of the requested genomic entity
        :type annotation_release: str
        :param species: The species the assembly name should belong to.
        :type species: str
        :return: Genome assembly identifier.
        :rtype: str
        """

        try:
            annotation_release_number = int(annotation_release)
        except ValueError:
            raise ConfigurationError(f"Annotation release {annotation_release} is not a number") from None

        if annotation_release_number < 96:
            return self._parse_genome_assembly_name_from_file_names(remote_file_infos)
        else:
            return self._parse_genome_assembly_name_from_summary_file(annotation_release, species)
