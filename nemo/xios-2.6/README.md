# CanXIOS

CanXIOS is the CCCma-maintained version of [XIOS](https://forge.ipsl.jussieu.fr/ioserver/wiki), an I/O server designed for efficient parallel input/output in climate and ocean models. This customized version is integrated into the CanESM infrastructure and currently used exclusively within CanNEMO for ocean modeling workflows.

## Deployment and compilation 

Deploy the CanXIOS libraries and executable by following these steps

1. Clone the CanNEMO repository with `--sparse`

        git clone --filter=blob:none --sparse git@gitlab.science.gc.ca:CanESM/CanNEMO.git

2. Checkout the CanXIOS subdirectory and clean up CanNEMO

        cd CanNEMO
        git sparse-checkout add nemo/xios-2.6
        cd ..
        mv CanNEMO/nemo/xios-2.6 ./CanXIOS 
        rm -rf CanNEMO

3. Compile CanXIOS using the machine architecture (`eccc-u2` in the current case). 

        # load the intel and NETCDF librairy
        . ssmuse-sh -x main/opt/intelcomp/inteloneapi-2022.1.2/intelcomp+mpi+mkl 
        . ssmuse-sh -x main/opt/hdf5-netcdf4/parallel/intelmpi-2022.1.2/static/inteloneapi-2022.1.2/01 
    
        # compile using the eccc-u2 architecture files
        cd CanXIOS
        ./make_xios --prod --arch intel.eccc-u2-xios-par --job 4

## Getting the official version 

The upstream version of XIOS was downloaded once for the official website https://forge.ipsl.jussieu.fr/ioserver/wiki following these steps:

1. connect to ubuntu container (to have access to `svn` on the U2 machine). 

        ssh scrd102@inter-eccc-ubuntu2204.science.gc.ca

2. download XIOS using svn

        svn co http://forge.ipsl.jussieu.fr/ioserver/svn/XIOS/trunk xios2_trunk


