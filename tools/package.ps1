$ErrorActionPreference = 'Stop'
$root = Split-Path -Parent $PSScriptRoot
$build = Join-Path $root 'build'
$stage = Join-Path $build ('.package-' + [guid]::NewGuid().ToString('N'))
$archive = Join-Path $build 'Ethermo-Windows-x64.zip'

& (Join-Path $PSScriptRoot 'build.cmd') (Join-Path $build 'portable') Release
if ($LASTEXITCODE -ne 0) { throw "Build failed with exit code $LASTEXITCODE" }

New-Item -ItemType Directory -Path $stage | Out-Null
try {
Copy-Item -LiteralPath (Join-Path $build 'portable/Release/ethermo.exe'), (Join-Path $build 'portable/Release/ethermo_gui.exe') -Destination $stage
# Both archives use the same list of examples, guides, data and notices.
foreach ($relative in Get-Content -LiteralPath (Join-Path $PSScriptRoot 'portable-files.txt')) {
    $source = $root
    foreach ($part in $relative.Split('/')) {
        $source = Join-Path $source $part
        $item = Get-Item -LiteralPath $source -Force
        if ($item.Attributes -band [IO.FileAttributes]::ReparsePoint) {
            throw "Linked package input: $relative"
        }
    }
    if ($item.PSIsContainer) { throw "Expected a package file: $relative" }
    $target = Join-Path $stage $relative
    [IO.Directory]::CreateDirectory([IO.Path]::GetDirectoryName($target)) | Out-Null
    Copy-Item -LiteralPath $source -Destination $target
}
Copy-Item -LiteralPath (Join-Path $stage 'data/LICENSE-NASA.txt'), (Join-Path $stage 'data/NOTICE-NASA.txt') -Destination $stage
# Adapt copied instructions to the archive layout; the developer guides remain unchanged.
$userDocs = Join-Path $stage 'docs/user'
foreach ($name in @('guide.md', 'dos-input.md', 'species-catalog.md')) {
    $text = [IO.File]::ReadAllText((Join-Path $userDocs $name), [Text.Encoding]::UTF8)
    if (-not $text.Contains('.\build\Release\ethermo.exe')) {
        throw "Expected executable path not found in $name"
    }
}
$dosPath = Join-Path $userDocs 'dos-input.md'
$dos = [IO.File]::ReadAllText($dosPath, [Text.Encoding]::UTF8)
$buildNote = 'Нужна предварительная [сборка](../../README.md#сборка); папка `build` создаётся при сборке.'
$dosIntro = 'В PowerShell из корня проекта создайте ASCII-файл (он одновременно является корректным UTF-8) и выполните расчёт:'
$catalogIntro = 'В PowerShell из корня проекта после сборки:'
$developerCheck = 'Необязательная воспроизводимая проверка: `py -3.12 tests/nasa_expanded_cantera.py <путь к ethermo.exe>` при установленной Cantera 3.2.'
$modelsText = [IO.File]::ReadAllText((Join-Path $userDocs 'data-and-models.md'), [Text.Encoding]::UTF8)
if (-not $modelsText.Contains($developerCheck)) { throw 'Expected developer-only verification text not found' }
$catalogText = [IO.File]::ReadAllText((Join-Path $userDocs 'species-catalog.md'), [Text.Encoding]::UTF8)
if (-not $dos.Contains($dosIntro) -or -not $catalogText.Contains($catalogIntro)) {
    throw 'Expected introductory text not found in packaged guides'
}
if (-not $dos.Contains($buildNote) -or -not $dos.Contains('build/dos-example.txt') -or
    -not $dos.Contains('build\dos-example.txt')) {
    throw 'Expected DOS example paths or build note not found'
}
foreach ($file in Get-ChildItem -LiteralPath $userDocs -Filter '*.md' -File) {
    $text = [IO.File]::ReadAllText($file.FullName, [Text.Encoding]::UTF8)
    $text = $text.Replace('.\build\Release\ethermo.exe', '.\ethermo.exe')
    $text = $text.Replace('build/dos-', 'dos-').Replace('build\dos-', 'dos-')
    $text = $text.Replace($buildNote, 'Для готового архива запустите команды из папки с `ethermo.exe`.')
    $text = $text.Replace($dosIntro, 'В PowerShell из распакованной папки создайте ASCII-файл (он одновременно является корректным UTF-8) и выполните расчёт:')
    $text = $text.Replace($catalogIntro, 'В PowerShell из распакованной папки:')
    $text = $text.Replace($developerCheck, 'Сценарий воспроизводимой проверки находится в исходниках проекта; для работы программы он не требуется.')
    if ($text.Contains('.\build\Release\ethermo.exe') -or $text.Contains('build/dos-') -or $text.Contains('build\dos-')) {
        throw "Unadapted build path remains in $($file.Name)"
    }
    [IO.File]::WriteAllText($file.FullName, $text, [Text.UTF8Encoding]::new($false))
}
$version = (Get-Content -LiteralPath (Join-Path $root 'VERSION') -Raw).Trim()
$startText = @"
Ethermo $version — Windows x64

1. Распакуйте весь архив в отдельную папку.
2. Откройте эту папку и дважды нажмите ethermo_gui.exe.
   Visual Studio, Python и другие средства разработки не нужны.
3. Программа откроет вкладку «Равновесное состояние» с примером воды.
   Оставьте H2O, P = 0.1 МПа, T = 3000 K и поле «Продукты (пусто: авто)» пустым.
   Нажмите «Рассчитать». Раздел «СОСТАВ, моль/кг» покажет вещества и их количества.
   Чтобы открыть своё DOS-задание или отчёт ASTRA, перетащите файл на окно программы
   или на ethermo_gui.exe. Проверьте открывшийся текст и нажмите «Рассчитать».
   Кнопка «Сохранить задание…» запишет отредактированный ввод для DOSBox в CP866.
   Если отчёт ASTRA содержит несколько заданий, выберите нужное в списке «Вариант отчёта».
   Для примера перетащите examples\water.inp. Он задаёт водяной пар при 1000 и 3000 K.
   В examples\water-helium.inp к двум порциям воды добавлен один моль гелия.
   Пример examples\water-volume.inp задаёт объём пара 1 м³/кг при 1000 и 3000 K.
   Пример examples\water-nitrogen.inp задаёт смесь 50% водяного пара и 50% азота по массе.
   Пример examples\salt-nitrogen.inp работает со встроенной базой NASA.
   При 1200 К образуется жидкий NaCl(L), при 2000 и 3000 К остаётся газ.
   С установленной ASTRA.BAS количество конденсата NaCl(c) немного отличается.
   Пример examples\ca-mg-chlorides.inp работает со встроенной базой NASA.
   Для более точного сравнения с DOSBox установите свою ASTRA.BAS.
   Оставьте список продуктов пустым. При 1200 К появятся оба конденсата солей.
   В examples\cobalt-carbon-dioxide.inp со своей ASTRA.BAS при 4000 К
   в результатах отдельно видны кобальт Co и угарный газ CO.
   В examples\xenon-fixed-dimer.inp со своей ASTRA.BAS оставьте поле
   продуктов пустым. Во всех трёх точках будет по 0,5 моль/кг Xe2.
   В examples\xenon-compositions.inp с той же базой рассчитаны две смеси
   Xe/Ar при двух давлениях и двух температурах. Всего восемь точек.
   В examples\silver-entropy.inp с той же базой оставьте продукты пустыми.
   При двух значениях энтропии получатся конденсат Ag(c) около 1000 К
   и газ Ag около 3000 К.
   Пример examples\sodium-ion.inp работает и без ASTRA.BAS. Оставьте
   список продуктов пустым. При 1000 К весь натрий в конденсате,
   при 3000 К программа находит газ, ионы и электроны.
   В examples\sodium-potassium.inp оставьте список продуктов пустым.
   При 1000 К появятся два конденсата, при 1500 К и выше в этом примере
   останется газ. Дополнительная база для примера не требуется.
   В examples\sodium-potassium-fix.inp зафиксировано по 0,25 моль/кг конденсата натрия и калия.
   Во встроенной базе при 350 К натрий остаётся твёрдым, а калий уже жидкий.
   Для examples\magnesium-nickel-aluminum.inp нужна ваша ASTRA.BAS из ASTRA.4/pc.
   В examples\twenty-elements.inp с той же базой сравните состав при 1000 и 2000 К.
   Оставьте список продуктов пустым. При нагреве весь барий перейдёт в газ.
   Положите её рядом с программой и оставьте поле продуктов пустым.
   Сравните набор конденсатов никеля и алюминия при 1700 и 1800 К.
   Для examples\copper-ion-fix.inp тоже нужна ASTRA.BAS. Команда FIX
   задаёт 0,01 моль/кг ионов меди. Программа сама определит остальные вещества.
   В examples\argon-helium-ion-fix.inp весь аргон задан в виде Ar⁺.
   Оставьте список продуктов пустым. Пример работает и без ASTRA.BAS.
   В examples\silicon-oxygen-traces.inp программа подберёт продукты при трёх температурах.
   При 500 К с установленной ASTRA.BAS в отчёте будут отмечены следы Si3.
   Для examples\xenon-energy-fix.inp установите ASTRA.BAS. Команда FIX задаёт
   количество Xe2, а энергия вычисляется из массовых долей Xe и Ar.
   В examples\helium-argon-noion-del.inp два состава и две пары значений P и T
   дают восемь точек. При Noion исключение Ar⁺ оставляет нейтральный аргон.
   Для examples\calcium-titanium-oxygen.inp установите ASTRA.BAS.
   Оставьте список продуктов пустым. Программа подберёт газы, ионы и конденсаты.
   Для examples\selenium-argon.inp тоже нужна ASTRA.BAS рядом с программой.
   При 3000 К основными продуктами будут Se, Se2 и Ar.
   Чтобы получить силикаты в examples\calcium-silicate-argon.inp
   и examples\oxide-mixture.inp, положите свою ASTRA.BAS рядом с программой.
   Встроенная база NASA содержит другой набор конденсатов.
   В examples\oxygen-argon-fix.inp заданы количества O и O3.
   Оставьте список продуктов пустым. Программа найдёт также O2 и Ar.
   В examples\steam-carbon-dioxide.inp заданы азот, водяной пар, углекислый газ и аргон при 1 м³/кг.
   Примеры examples\he-ar-*.inp показывают поиск температуры для двух составов He/Ar.
   В examples\inbibl-he-ar.inp и examples\incomp-he-ar.inp таблицы заданы прямо в файле.
   В этих двух учебных примерах использованы искусственные коэффициенты.
   Оставьте поле продуктов пустым и используйте границы поиска 1000 и 4000 K.
   В примерах he-ar-*.inp можно подключить ASTRA.BAS. Таблица из самого задания имеет приоритет.
   В examples\he-ar-compositions.inp заданы четыре состава при двух температурах.
   Повторное присваивание N0 или N1 продолжает список долей.
   В examples\inbibl-argon-ion.inp заданы учебные свойства аргона, иона и электрона.
   Оставьте список продуктов пустым. Получится примерно по 9,61 моль/кг Ar+ и электронов.
   В учебном примере examples\inbibl-argon-fix.inp количество Ar2 задано через FIX.
   При пустом списке продуктов получится 1 моль/кг Ar2 и примерно 10,516 моль/кг Ar.
   В examples\incomp-argon-ion.inp ионы He+ берутся из встроенной базы.
   Оставьте список продуктов пустым. При 1000 К получится около 1,917 моль/кг Ar+.
   В учебном примере examples\inbibl-carbon.inp заданы газ C и конденсат K*C с искусственными коэффициентами.
   При пустом списке продуктов программа сама рассчитает количества обеих фаз.
   Для поиска температуры по объёму и энтропии откройте examples\inbibl-carbon-entropy.inp.
   С теми же учебными коэффициентами при границах 1000 и 4000 К получатся примерно 1800 и 2999 К.
   В examples\air.inp задана смесь 77% N2 и 23% O2 по массе; examples\carbon-dioxide.inp задаёт CO2.
   Пример examples\air-carbon-dioxide.inp объединяет азот, кислород и CO2.
   В examples\nitrogen-step.inp заданы два давления и 129 температур. Оставьте список
   продуктов пустым. Для каждого давления программа сама подберёт вещества при каждой температуре.
   Для расчёта с ионизацией откройте examples\air-ion.inp или examples\steam-ion.inp.
   В examples\carbon-argon-ion.inp можно проследить появление конденсированного углерода.
   В examples\co2-steam-ion.inp заданы две смеси CO2 с паром при разных объёмах.
   Каждый пример содержит два состава и по четыре состояния для каждого состава.
   В examples\steam-helium-step.inp программа определяет температуру и состав
   продуктов по внутренней энергии и объёму. Два состава дают 12 точек.
   В examples\shock-argon.inp проверьте четыре состояния за фронтом ударной волны.
   Список продуктов оставьте пустым. Для всех точек задано давление за фронтом 0,3 МПа.
   В examples\frex-hydrogen.inp заданы пять давлений в камере и два выходных сечения.
   Оставьте список продуктов пустым, чтобы программа сама подобрала газы, ионы и электроны.
   Чтобы взять термоданные из своей DOS-версии,
   положите ASTRA.BAS рядом с ethermo_gui.exe. Подробности и ограничения — в docs\user\dos-input.md.
   Пример с ионизацией — examples\xenon-ion.inp. С локальной базой в результат входят Xe, Xe2, Xe+ и электроны.
4. Руководство: docs\user\guide.md; описание DOS-ввода: docs\user\dos-input.md.
   Эти файлы можно открыть в Блокноте. Состав и точность ограничены встроенной базой;
   прочтите предупреждения в отчёте. Лицензия NASA: LICENSE-NASA.txt и NOTICE-NASA.txt.

Для командной строки файл ethermo.exe находится рядом с ethermo_gui.exe.
"@
[IO.File]::WriteAllText((Join-Path $stage 'README.txt'), $startText, [Text.UTF8Encoding]::new($true))
Compress-Archive -Path (Join-Path $stage '*') -DestinationPath $archive -Force
Write-Host "Archive: $archive"
} finally {
  $resolvedBuild = (Resolve-Path -LiteralPath $build).Path
  $resolvedStage = (Resolve-Path -LiteralPath $stage).Path
  if ([IO.Path]::GetDirectoryName($resolvedStage) -ne $resolvedBuild -or
      [IO.Path]::GetFileName($resolvedStage) -notmatch '^\.package-[0-9a-f]{32}$') {
    throw "Unexpected temporary package path: $resolvedStage"
  }
  Remove-Item -LiteralPath $resolvedStage -Recurse -Force
}
