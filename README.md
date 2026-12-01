# Ethermo 2

Программа для расчёта химического и фазового равновесия при заданных температуре и давлении. Текущая версия предназначена для Windows: доступные интерфейсы — командная строка и графическое окно. Модель и входные данные имеют существенные ограничения; см. [руководство](docs/user/guide.md) и [источники](docs/user/data-and-models.md).

## Сборка

Требуются Visual Studio с C++ Build Tools, Windows SDK и CMake с CTest. В PowerShell из корня проекта, если `cmake` и `ctest` доступны в PATH:

```powershell
cmake -S . -B build -A x64
cmake --build build --config Release
ctest --test-dir build -C Release --output-on-failure --no-tests=error
```

Проверяйте `$LASTEXITCODE` после каждой команды. Если CMake не в PATH, укажите путь к установленному CMake или воспользуйтесь `cmd.exe /c tools\test.cmd`: этот скрипт ищет инструменты через PATH или Visual Studio Installer, собирает проект и запускает полный CTest. Нужна интерактивная Windows-сессия для GUI-теста. Проверен генератор Visual Studio 18 x64; другие установки и генераторы могут требовать выбора через `-G`.

## Пример

```powershell
.\build\Release\ethermo.exe --temperature 2500 --pressure-pa 100000 --species H2=2 --species O2=1 --candidates H2,O2,H,O,OH,H2O
```

Программа возвращает JSON: например, при этих входах H₂O составляет около 1,87943 моль. Результат ограничен явно выбранными кандидатами; это не подтверждение физической точности модели. Графический интерфейс запускается так:

```powershell
.\build\Release\ethermo_gui.exe
```

Описание полей окна, пример для смеси окислителя 70/30 и коды ошибок — в [руководстве](docs/user/guide.md). Кинетика, транспорт и адиабатические задачи пока не реализованы.
