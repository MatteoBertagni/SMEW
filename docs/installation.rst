Installation and builds
=======================

Install from PyPI
-----------------

As in the README, the basic installation is:

.. code-block:: console

   pip install smew

To also include optional extras from PyPI, install e.g.
``pip install "smew[notebooks]"`` (for the Jupyter notebooks) or
``pip install "smew[all]"`` (``dev``, ``docs``, and ``notebooks``).

Use Python 3.11 or newer. If a ready-to-install package (called a *wheel*) is
available for your system and Python version, it already contains the fast
versions of the model equations and the cminpack solver used to solve them.
You do not need a C compiler to install it. Numba is installed automatically;
it translates numerical functions into fast machine code the first time you
use them. See :doc:`usage` to choose how the model runs and which solver it uses.

macOS wheels require macOS 15 or newer on both Apple Silicon and Intel Macs.

For an isolated environment, use Python's built-in ``venv``:

.. code-block:: bash

   # Create a separate Python environment for SMEW.
   python -m venv .venv

   # Activate the environment: choose the command for your terminal.
   source .venv/bin/activate          # Linux or macOS
   .\.venv\Scripts\Activate.ps1      # Windows PowerShell
   .venv\Scripts\activate.bat        # Windows Command Prompt

   # Install SMEW in the activated environment.
   pip install smew

If no ready-to-install package is available for your system and Python version,
pip tries to build SMEW on your computer. This requires a C compiler. Use the
command below to install only a ready-to-install package; if none is available,
pip stops and reports an error:

.. code-block:: console

   python -m pip install --only-binary=smew smew

Editable development installation
---------------------------------

Clone the repository and enter its root directory:

.. code-block:: bash

   # Download the SMEW source code.
   git clone https://github.com/MatteoBertagni/SMEW.git

   # Open the downloaded project folder.
   cd SMEW

Activate your virtual environment, then **choose one** editable install option.

**With C extensions and tools for testing and building the docs**, run this command:

.. code-block:: bash

   pip install -e ".[dev,docs]"

**With C extensions and the base dependencies**, run both Spin setup commands:

.. code-block:: bash

   pip install spin
   spin install-native

**Without a C compiler**, run both commands below:

.. code-block:: bash

   pip install spin
   spin install-python

After either Spin install, you can add optional extras from your local
checkout without pulling from PyPI. Run this in the same virtual environment
(prefix with ``SMEW_BUILD_NATIVE=0`` if you installed without a C compiler):

.. code-block:: bash

   pip install -e ".[dev,docs]"        # testing, packaging, and documentation tools
   pip install -e ".[notebooks]"       # pandas and JupyterLab for the notebooks
   pip install -e ".[all]"             # all optional extras (dev, docs, notebooks)

The ``dev`` extra installs the testing, packaging and marimo tools; ``docs``
installs Sphinx and the Jupyter notebook execution dependencies; ``notebooks``
installs ``pandas``, ``jupyterlab`` and ``ipykernel`` for running the example
and comparison notebooks; ``all`` installs all three. Both ``dev`` and ``docs``
include Spin, which provides the development commands below on all platforms.
Omit any extra when it is not needed. Building the C extensions requires a C
compiler (GCC/Clang on Linux or macOS, or MSVC Build Tools on Windows).
Pip installs Cython and the other build dependencies in
an isolated build environment. cminpack is bundled in the repository; no
separate MINPACK library is required.

The Python package lives in ``src/smew``.

.. note::

   On Linux, you may also need to install Python's development files to build
   the C extensions. On Ubuntu or Debian, these are provided by ``python3-dev``
   (or a version-specific package such as ``python3.11-dev``). Use the package
   that matches your Python version.

Ordinary Python edits become available in the editable installation. Restart
the interpreter or notebook kernel after edits, since imported modules and
Numba specializations remain in memory. Changes to the Cython-compiled
equations or native solver also need a rebuild:

.. code-block:: console

   spin install

This sets ``SMEW_BUILD_NATIVE=1`` for the installation. Restart Python after rebuilding
to load the new extensions. Edit ``src/smew/equations.py`` and its declarations in
``src/smew/equations.pxd``; generated files under ``build/`` are overwritten.

Python mode for debugging and experiments
--------------------------------------------

Use Python mode to follow a calculation step by step, inspect intermediate
values, or try changes to the model equations. It is slower than the compiled
mode, but makes it easier to understand and investigate the model's behaviour.

If SMEW is already installed, you can select Python mode without reinstalling
anything. Put the following in the **first cell of your notebook**, or at the
top of your script, before importing Numba or SMEW:

.. code-block:: python

   import os

   # Run the model as Python code, using SciPy to solve the equations.
   os.environ["NUMBA_DISABLE_JIT"] = "1"
   import smew

Restart the notebook kernel and run the cells from the top after changing
this setting. Also restart after editing SMEW's Python files so that your
changes are loaded. For a script, start a new run. See :doc:`usage` for more
about choosing the solver mode.

``spin install-python`` sets ``SMEW_BUILD_NATIVE=0`` only for the installation process.
This skips the C extensions. If they are unavailable at import, SMEW logs an error
and automatically uses Python/SciPy ``fsolve`` for chemistry calculations;
other numerical helpers can still use Numba. To run all calculations in
Python for debugging, keep ``NUMBA_DISABLE_JIT`` set to ``"1"`` as shown above.
With that setting, SMEW does not try to load the native extensions.

.. note::

   If you previously built C extensions in this folder, their files may remain.
   They do not need to be removed to use Python mode. To check an installation
   with no C extensions at all, run ``spin clean-build`` before
   ``spin install-python``. This removes generated extensions and package build
   files, including the ``build/`` and ``dist/`` folders.

Spin commands
-------------

Activate your Python environment, then run Spin from the repository root.
`Spin <https://github.com/scientific-python/spin>`_ is installed by either the
``dev`` or ``docs`` extra. You can also install it separately with
``python -m pip install "spin>=0.19,<1"``.

Run ``spin --help`` to list commands and ``spin test --help`` for command help.
Each command uses the Python interpreter running Spin.

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Command
     - Purpose
   * - ``spin build`` / ``spin build-native``
     - Build a native source distribution and wheel under ``dist/``.
   * - ``spin build-python``
     - Build a ready-to-install Python package without C extensions.
   * - ``spin install`` / ``spin install-native``
     - Rebuild extensions in the editable installation.
   * - ``spin install-python``
     - Reinstall the editable project without building extensions.
   * - ``spin docs`` / ``spin docs-check``
     - Build HTML and execute a copy of ``notebooks/Example.ipynb``; ``docs-check``
       rereads all sources. See :doc:`contributing`.
   * - ``spin test``
     - Run Python and compiled suites in separate processes, including
       full-year regressions.
   * - ``spin test-serial``
     - Run the same suites without parallel Python workers.
   * - ``spin example``
     - Open the existing interactive marimo example.
   * - ``spin check-notebooks``
     - Check the marimo example's structure; does not execute ``notebooks/Example.ipynb``.
   * - ``spin update-baseline --case default``
     - Intentionally replace one regression baseline after reviewing a change.
   * - ``spin clean-build``
     - Remove generated native extensions, Numba cache files (``*.nbc``, ``*.nbi``),
       ``build/``, ``dist/`` and egg metadata.
   * - ``spin clean-docs``
     - Remove ``docs/_build/``, ``docs/_generated/`` and ``docs/.jupyter_cache/``.
   * - ``spin clean``
     - Run both ``clean-build`` and ``clean-docs``.

Pass extra pytest, Sphinx or build options after ``--``:

.. code-block:: console

   spin test -- -k physical
   spin docs -- -D nb_execution_mode=off
   spin build-python -- --wheel

The test command runs both backends in separate processes, stopping if either
fails. Build and installation commands set their native-build option only in
the child process; your terminal's environment is preserved.
