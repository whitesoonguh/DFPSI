### To be written.

### 1. Setting-up the Repository

You need to install openfhe first. The code will install the newest HEXL-supported openfhe with a simple patch to apply 40-bit noise flooding.

```
git clone https://github.com/openfheorg/openfhe-configurator.git 
bash build_openfhe.sh
```

After then, you can build the project by the following commands

```
cmake -S . -B build -DOpenFHE_DIR=$PWD/openfhe-configurator/openfhe-staging/install/lib/cmake/OpenFHE
cmake --build build -j4
```

Enjoy!
