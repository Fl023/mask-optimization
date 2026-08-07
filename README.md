## **Building the Project**

### **Linux (Ninja)**

```bash
cmake --preset default-linux
cmake --build build/default-linux

```

### **Windows (Visual Studio)**

```bash
cmake --preset default-windows
cmake --build build/default-windows --config Release

```

---

## **Usage**

Run the executable by passing the target GDS file and configuration file:

```bash
./maskOpt <GDS_file> <config_file> [output_directory]

```

### **Benchmark Variants**

The build system generates multiple executables to evaluate performance across different optimization stages:

* `maskOpt_Baseline`

* `maskOpt_Separated`

* `maskOpt_Parallel`

* `maskOpt_Intervals`

* `maskOpt_Allocations`

* `maskOpt_Hoisting`