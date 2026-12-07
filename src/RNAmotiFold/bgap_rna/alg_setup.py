from __future__ import annotations

import configparser
import logging
import multiprocessing
import multiprocessing.pool
import shutil
import subprocess
from pathlib import Path
from typing import NamedTuple

import RNAmotiFold.input.dependency_finder
from RNAmotiFold.Misc.ValueObjects import pos_int

import RNAmotiFold

logger = logging.getLogger(__name__)


class CompilationResult(NamedTuple):
    success: bool
    obj: _AlgorithmCompilation
    stderr: str = ""


class _AlgorithmCompilation:
    def __init__(
        self,
        algorithm: str,
        gapcM_path: Path | None = None,
        perl_path: Path | None = None,
        make_path: Path | None = None,
    ):
        self.algorithm: str = algorithm
        self.compiled: bool = False
        self._gapcM_path: Path | None = gapcM_path
        self._perl_path: Path | None = perl_path
        self._make_path: Path | None = make_path

    def move(self, source_dir: Path, destination_dir: Path) -> None:
        logger.debug(
            f"Moving {self.algorithm} from {source_dir} to {destination_dir}"
        )
        source_file: Path = source_dir.joinpath(self.algorithm)
        destination_file: Path = destination_dir.joinpath(self.algorithm)
        shutil.move(source_file, destination_file)

    @property
    def algorithm_options(self) -> list[str]:
        match self.algorithm:
            case (
                "RNAmotiFold"
                | "RNAmoSh"
                | "RNAmotiCes"
                | "RNAmotiFoldMotmicro"
                | "RNAmoShMotmicro"
                | "RNAmotiCesMotmicro"
                | "RNAmotiAlign"
                | "RNAmotiAlignMotmicro"
            ):
                options: list[str] = [
                    "-t",
                    "--kbacktrace",
                    "--kbest",
                    "--no-coopt-class",
                ]
            case (
                "RNAmotiFold_pfc"
                | "RNAmoSh_pfc"
                | "RNAmotiCes_pfc"
                | "RNAmotiFold_motmacro_pfc"
                | "RNAmoSh_motmacro_pfc"
                | "RNAmotiCes_motmacro_pfc"
                | "RNAmotiFold_subopt"
                | "RNAmoSh_subopt"
                | "RNAmotiCes_subopt"
                | "RNAmotiAlign_subopt"
                | "RNAmotiFold_motmacro_pfc"
                | "RNAmotiFold_motmacro_subopt"
                | "RNAmoSh_motmacro_subopt"
                | "RNAmotiCes_motmacro_subopt"
                | "RNAmotiAlign_motmacro_subopt"
            ):
                options: list[str] = ["-t"]
            case _:
                raise ValueError(
                    f"Unrecognized algorithm {self.algorithm}, could not set options for compilation"
                )
        return options

    @property
    def gap_file(self) -> str:
        # This is a bit of mess rn, maybe I should move each algorithm into its own gap-file ?
        if "RNAmotiAlign" in self.algorithm:
            if "pfc" in self.algorithm or "subopt" in self.algorithm:
                return "RNAmotiAlign_subopt_pfc.gap"
            else:
                return "RNAmotiAlign.gap"
        elif "pfc" in self.algorithm or "subopt" in self.algorithm:
            return "RNAmotiFold_subopt_pfc.gap"
        else:
            return "RNAmotiFold.gap"

    @property
    def compile_call(self) -> list[str]:
        call: list[str] = []
        call.append(str(self.gapcM_path.resolve()))
        call.extend((
            *self.algorithm_options,
            "-i",
            f"{self.algorithm}",
            "-o",
            f"{self.algorithm}.cc",
            self.gap_file,
        ))
        return call

    @property
    def add_options_call(self) -> list[str]:
        call: list[str] = []
        perlscript_path: str = str(
            Path("Misc") / "Applications" / "addRNAoptions.pl"
        )
        makefile_path = f"{self.algorithm}.mf"
        call.extend((
            str(self.perl_path.resolve()),
            perlscript_path,
            makefile_path,
            "0",
        ))
        return call

    @property
    def make_call(self) -> list[str]:
        call: list[str] = []
        call.extend((
            str(self.make_path.resolve()),
            "-f",
            f"{self.algorithm}.mf",
        ))
        return call

    @property
    def gapcM_path(self) -> Path:
        if (
            self._gapcM_path is None
        ):  # If nothing was set we check if we can find the dependency
            self._gapcM_path = RNAmotiFold.input.dependency_finder.find(
                "gapcM"
            )  # This raises Errors if the dependency is not found
        return self._gapcM_path

    @property
    def perl_path(self) -> Path:
        if (
            self._perl_path is None
        ):  # If nothing was set we check if we can find the dependency
            self._perl_path = RNAmotiFold.input.dependency_finder.find(
                "perl"
            )  # This raises Errors if the dependency is not found
        return self._perl_path

    @property
    def make_path(self) -> Path:
        if self._make_path is None:
            self._make_path = RNAmotiFold.input.dependency_finder.find(
                "make"
            )
        return self._make_path


def work_func(comp_obj: _AlgorithmCompilation) -> CompilationResult:
    try:
        logger.debug(
            f"Compiling {comp_obj.algorithm} with gapcM at {comp_obj.gapcM_path}"
        )
        logger.debug(f"Using call {comp_obj.compile_call} for compilation")
        subprocess.run(
            comp_obj.compile_call,
            check=True,
            cwd=RNAmotiFold.RNALOOPS_PATH,
            capture_output=True,
        )
        logger.debug(f"gapcM compile for {comp_obj.algorithm} successful")
        subprocess.run(
            comp_obj.add_options_call,
            check=True,
            cwd=RNAmotiFold.RNALOOPS_PATH,
            capture_output=True,
        )
        logger.debug(
            f"Adding RNA options to make file for {comp_obj.algorithm} successful"
        )
        subprocess.run(
            comp_obj.make_call,
            check=True,
            cwd=RNAmotiFold.RNALOOPS_PATH,
            capture_output=True,
        )
        logger.debug(f"Making file for {comp_obj.algorithm} successful")
        return CompilationResult(True, comp_obj)
    except subprocess.CalledProcessError as exc:
        logger.debug(
            f"Error raised during compilation of {comp_obj.algorithm}: {exc.stderr}"
        )
        return CompilationResult(False, comp_obj, exc.stderr)
    finally:
        filenames = [
            f"{comp_obj.algorithm}{x}"
            for x in [
                ".mf",
                ".o",
                ".d",
                ".cc",
                ".hh",
                "_main.cc",
                "_main.o",
                "_main.d",
            ]
        ]
        generated_files: list[Path] = [
            RNAmotiFold.RNALOOPS_PATH.joinpath(x).resolve()
            for x in filenames
        ]
        for file in generated_files:
            if file.exists():
                file.unlink()


def worker_init():
    logging.basicConfig(
        level=logging.DEBUG,
        format="%(asctime)s:%(processName)s:%(levelname)s:%(message)s",
        force=True,
    )


def setup_algorithms(
    gapcM_path: Path | None,
    perl_path: Path | None,
    make_path: Path | None,
    algorithms: list[str],
    poolboys: int,
) -> bool:
    compilation_list: list[_AlgorithmCompilation] = []
    # Create and list AlgorithmCompilation Objects for each algorithm we want to compile
    for algorithm in algorithms:
        new_obj = _AlgorithmCompilation(
            algorithm, gapcM_path, perl_path, make_path
        )
        compilation_list.append(new_obj)

    The_Pool = multiprocessing.Pool(
        processes=poolboys,
        initializer=worker_init,
    )  # Create the pool of workers
    joblist: list[multiprocessing.pool.AsyncResult[CompilationResult]] = []

    for job in compilation_list:
        obj: multiprocessing.pool.AsyncResult[CompilationResult] = (
            The_Pool.apply_async(work_func, (job,))
        )
        joblist.append(obj)
    The_Pool.close()
    The_Pool.join()
    results = [obj.get() for obj in joblist]
    failed = [obj for obj in results if not obj.success]
    if any(failed):
        for fail in failed:
            logger.critical(
                rf"Errors occured during compilation of {fail.obj.algorithm}: {fail.stderr}"
            )
        return False
    else:
        cleared = [obj.obj for obj in results if obj.success]
        logger.info("All compilations successfull, moving binaries...")
        for comp_obj in cleared:
            comp_obj.move(
                RNAmotiFold.RNALOOPS_PATH, RNAmotiFold.RNAMOTIFOLD_BIN
            )
        return True


def get_dependency(
    configurer: configparser.ConfigParser,
    dependency: str,
) -> Path | None:
    path = configurer.get(
        configurer.default_section, f"{dependency}_path", fallback=None
    )
    if path is None or path == "":
        return RNAmotiFold.input.dependency_finder.find(dependency)
    else:
        return Path(
            configurer.get(configurer.default_section, f"{dependency}_path")
        )


def main(
    algorithms: list[str],
    gapcM_path: Path | None,
    perl_path: Path | None,
    make_path: Path | None,
    workers: int,
) -> int:
    """main setup function that checks for the gap compiler, installs it if necessary, fetches newest motif sequences and (re)compiles all preset algorithms (RNAmotiFold, RNAmoSh, RNAmotiCes)"""
    config = configparser.ConfigParser(allow_no_value=True)
    with open(RNAmotiFold.RNAMOTIFOLD_INSTALL_CONFIG, "r+") as of:
        config.read_file(
            of, source=str(RNAmotiFold.RNAMOTIFOLD_INSTALL_CONFIG)
        )
    # Ensure we have some GAPC path set somewhere
    if gapcM_path is None:
        gapcM_path = get_dependency(config, "gapcM")

    if perl_path is None:
        perl_path = get_dependency(config, "perl")

    if make_path is None:
        make_path = get_dependency(config, "make")

    logger.info(
        f"Using gapcM at {gapcM_path}, perl at {perl_path}, and make at {make_path}"
    )
    done = setup_algorithms(
        gapcM_path, perl_path, make_path, algorithms, pos_int(workers)
    )
    if done:
        config.set(config.default_section, "gapcM_path", str(gapcM_path))
        config.set(config.default_section, "perl_path", str(perl_path))
        config.set(config.default_section, "make_path", str(make_path))
        with open(RNAmotiFold.RNAMOTIFOLD_INSTALL_CONFIG, "w+") as of:
            config.write(of)
        logger.info(
            "Algorithms are all set up, you can now use RNAmotiFold"
        )
        return 0
    else:
        logger.critical(
            "Something went wrong compiling the RNAmotiFold algorithms, please check outputs"
        )
        return 1
