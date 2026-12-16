# exoplanetpie with photodyn under WSL (recommended for heavy photodyn work)

The photodyn module runs fastest under Linux. On Windows 11 that is WSL (Windows Subsystem for Linux), which also
shows the program's windows on the Windows desktop. In a test on 4 cores the perturber search ran 4-5 times
faster under Linux than in the Windows .exe. The .exe stays the simple choice for users without Python.

## 1. WSL and Ubuntu (once)

In a Windows terminal (PowerShell) run as administrator:

    wsl --install

and restart the computer. Ubuntu starts and asks for a Linux user name and password. Afterwards open
*Ubuntu* from the Start menu.

## 2. exoplanetpie and photodyn

You need the Python source of exoplanetpie (the folder with ExoPlanetPie.py and requirements.txt), e.g. in
`D:\exoplanetpie`, which WSL sees as `/mnt/d/exoplanetpie`. In the Ubuntu terminal:

    git clone -b nplanet https://github.com/svaverbe/photodyn2p.git ~/photodyn2p
    bash ~/photodyn2p/exoplanetpie/setup_wsl.sh /mnt/d/exoplanetpie

The script asks once for the Linux password (installation of Linux packages), installs Miniforge (conda) if
there is no conda yet, makes the environment `epp` with all packages, adds the photodyn module to exoplanetpie
and ends with a test. It takes 10-20 minutes, mostly downloads.

## 3. Start

Open a new Ubuntu terminal and type

    exoplanetpie

## Updating

    cd ~/photodyn2p && git pull
    bash ~/photodyn2p/exoplanetpie/setup_wsl.sh /mnt/d/exoplanetpie

(the second run only updates the module and the scripts).

## Notes

- Work folders on the Windows disk (`/mnt/c`, `/mnt/d`) work, but reading and writing there is slower than in the
  Linux home folder. For long runs with many files a folder under `~` is faster.
- Leave the Ubuntu terminal open while a fit or search runs.
- Help pages open in the Windows browser (via `wslview`, installed by the script).
- Options of the script: `--env NAME` (another environment name), `--no-apt` (no Linux packages, no sudo).
