# GPU-ускорение одномерной MUSCL-схемы (CPU / CUDA)

Данный репозиторий содержит CPU- и GPU-реализации одномерной численной схемы типа MUSCL для решения гиперболической системы уравнений. GPU-версия реализована с использованием CUDA и предназначена для анализа ускорения вычислений по сравнению с последовательной CPU-реализацией.

Работа выполнена в рамках учебного проекта и сопровождается подробным отчётом с анализом вычислительной сложности и экспериментальными измерениями времени выполнения.

---

## Структура репозитория
`cuda_project/`
* `muscl_cpu/` — CPU-реализация (C++)
* `muscl_gpu/` — GPU-реализация (CUDA)
* `results/` — Результаты измерений и скрипты анализа
    * `compare_cpu_gpu.py` — Скрипт построения графиков
    * `*.png` — Графики ускорения и времени
* `отчет/` — LaTeX-отчёт и итоговый PDF
* `README.md` — Описание проекта и инструкции

---

## Требования

### CPU-версия
- ОС Windows
- Компилятор MSVC (Visual Studio, `cl`)
- Поддержка стандарта C++17

### GPU-версия
- NVIDIA GPU (архитектура Pascal и выше)
- CUDA Toolkit (рекомендуется версия 11+)
- Компилятор `nvcc`

---

## Компиляция и запуск

Для сборки проекта требуются установленные компиляторы **cl** (MSVC) и **nvcc** (NVIDIA CUDA).

### 1. Компиляция

**CPU-версия (Microsoft Visual C++):**

Откройте *Developer Command Prompt for Visual Studio* и выполните:

```bat
cl /O2 /std:c++17 ^
 main.cpp solver.cpp time_integrator.cpp rhs_full.cpp ^
 boundary.cpp compute_dt.cpp physics.cpp ^
 initial_condition.cpp io.cpp pin.cpp ^
 reconstruction.cpp rhs.cpp solution.cpp ^
 /Fe:solver_cpu.exe
```

**GPU-версия (CUDA):**

Откройте *Developer Command Prompt for Visual Studio* и выполните:

```bat
nvcc -O2 -std=c++17 -rdc=true ^
 -gencode arch=compute_75,code=sm_75 ^
 main.cpp solver.cpp time_integrator.cpp rhs_full.cpp ^
 boundary.cpp compute_dt.cpp physics.cpp initial_condition.cpp ^
 pin.cpp io.cpp solution.cpp ^
 reconstruction_cuda.cu flux_cuda.cu rhs_cuda.cu ^
 -o solver_gpu.exe
```

**Примечание по архитектуре GPU:**

- `sm_75` — RTX 20xx  
- `sm_86` — RTX 30xx  
- `sm_89` — RTX 40xx  

При необходимости замените значение `sm_xx` на архитектуру вашей видеокарты.

---

### 2. Запуск

```bat
solver_cpu.exe
solver_gpu.exe
```



## Экспериментальные данные и результаты

Результаты экспериментальных измерений времени выполнения CPU- и GPU-версий
сохранены в директории `results/`.

### Структура директории `results/`

- `cpu/` — результаты измерений для CPU-реализации:
  - `timing_cpu_*.txt` — файлы с измерениями времени выполнения для различных размеров сетки `N_x`;
  - `cpu_plot.png` — график зависимости времени вычислений от размера сетки;
  - `time_analyze.py` — вспомогательный скрипт анализа временных данных.

- `gpu/` — результаты измерений для GPU-реализации:
  - `timing_gpu_*.txt` — файлы с измерениями времени выполнения для различных размеров сетки `N_x`;
  - `gpu_plot.png` — график зависимости времени вычислений от размера сетки;
  - `time_analyze.py` — вспомогательный скрипт анализа временных данных.

- Файлы в корне директории `results/`:
  - `compare_cpu_gpu.py` — скрипт для сравнения производительности CPU и GPU версий;
  - `rhs_time_cpu_gpu.png` — сравнение времени вычисления правой части;
  - `speedup_cpu_gpu.png` — график ускорения GPU относительно CPU.

Эксперименты проводились для различных размеров пространственной сетки `N_x`.
Полученные данные используются для анализа масштабируемости алгоритма
и оценки эффективности GPU-ускорения.
