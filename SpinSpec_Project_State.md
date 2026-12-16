# Актуальное состояние SpinSpec — 16 декабря 2026 года

**Публичная версия:** SpinSpec **1.2.0** · https://nmrspec.org  
**Репозиторий:** https://github.com/scleroze/SpinSpec  
**Примечание:** сведения ниже в разделе «История до 19 ноября» являются архивом и **не описывают текущие задачи**.

## Desktop — 16 декабря 2026 года

**Отдельная экспериментальная ветка:** `desktop-16spin`. Контрольный коммит `fdb51de04278deafebda2aa83fd907e1494d0d1c` (Add Qt GUI, local frequency windows and isotope abundance modeling) отправлен на GitHub пользователем. Публичная ветка `main` и веб-сервис не изменяются при разработке Desktop.

### Вычислительное ядро

- C, OpenBLAS/LAPACKE; точная диагонализация блоков по проекции полного спина, до 16 ядер со спином 1/2. Не использовать слабосвязное приближение вместо полного изотропного J-гамильтониана. Хранение собственных векторов по секторам, обработка оператора наблюдения плитками, внешняя сортировка переходов с ограниченным буфером (64 MiB). Сначала диагонализируются наиболее крупные блоки.
- `desktop/observer.c`: знаковые веса gamma/(2 gamma_H) при перевороте одного спина; гамма-взвешенный поперечный оператор. `desktop/spectrum.c`: агрегация квадратов амплитуд по парам энергетических уровней, включая вырожденные уровни; проверка суммы сил D/8 * sum((gamma_i/gamma_H)^2), где D=2^N. `desktop/binary_spectrum.c`: SSP v1, 64-байтный заголовок, записи уровней и пар по 16 байт. AC и DC учитываются раздельно.
- SSP v1 хранит неотрицательные силы переходов и не хранит групповые компоненты. `ssp_read.c` валидирует структуру файла, экспортирует CSV, формирует частотную сетку и локальные окна. `frequency_grid.c`: линейное распределение силы по двум соседним узлам, сохранение суммы и первого момента. `lorentz_fft.c`, `grid_broaden.c`: лоренцево уширение с нормировкой на площадь и FFT. Локальное окно учитывает далёкие хвосты с оценкой ошибки интерполяции. DC в текущих AC-кривых Desktop исключён, в SSP сохранён.
- Полная 16-спиновая модель TEP имеется в `desktop/testdata/TEP16_earth.set` (параметры модели, не утверждение о независимой литературной верификации всех J). 16-спиновые расчёты выполнялись пользователем через CLI и, с 15 декабря, через GUI. Ограничение GUI шестью спинами снято. Научные скрипты и часть результатов пока остаются локальными, не включены в контрольный коммит.

### Интерфейс и изотопы

- Qt 6 Widgets, C++17, `desktop/gui/`. Пользователь проверил загрузку/сохранение .set, редактирование симметричной J-матрицы, масштабирование X/Y, переключение частотных окон, автоматическое перестроение при изменении параметров графика, цвета окон, компактные числовые поля, выбор изотопов и автоматическую группировку.
- После расчёта изменение окна и FWHM повторно использует SSP; диагонализация не повторяется. На графике площадь-нормированная кривая умножается на pi*FWHM/2 для постоянной высоты изолированной линии; исходный CSV остаётся площадь-нормированным.
- `spin_groups.h` предлагает группы по гамма (допуск 0.01 MHz/T), химическому сдвигу (0.001 ppm) и отсортированным наборам J-связей с каждой группой (0.001 Hz). Это кандидатные группы наблюдения и частотные окна, а не доказательство строгой магнитной эквивалентности; расчёт отдельных операторов групп подключён и проверен на малых системах.
- `isotope_mix.cpp`: режим полностью обогащённого образца либо природного содержания одного переменного положения 13C (p=0.0107) или 29Si (p=0.04685). При отсутствии магнитного изотопа соответствующий спин исключается, остальные параметры сохраняются. Смесь на шкале полной размерности: p*S_N + 2*(1-p)*S_(N-1). Изотопологи складываются некогерентно. Сохраняются исходные SSP, модель и метаданные смеси. Изотопные сдвиги остальных ядер не моделируются; дейтерий не учитывается. Пользователь подтвердил работу на кремнии; `test_isotope_mix.py` предназначен для интеграционной проверки реальных исполняемых файлов.
- 15N остаётся полностью обогащённым даже в режиме Natural abundance (C/Si). Если переменного C/Si нет, рассчитывается заданная система. Природный азот, 14N, квадрупольные взаимодействия и произвольные спины отложены; не подменять 14N спином 0. Несколько переменных положений и произвольные проценты пока не реализованы.

### Сборка (Windows, MSYS2 UCRT64)

Из корня репозитория, при установленных GCC, OpenBLAS, GSL, Qt 6 (Widgets и Svg), CMake, Ninja:

```bash
mkdir -p build
gcc -std=c11 -O3 -Wall -Wextra -Wpedantic desktop/main.c desktop/basis.c desktop/hamiltonian.c desktop/diagonalize.c desktop/observer.c desktop/energy_levels.c desktop/spectrum.c desktop/set_reader.c desktop/run_store.c desktop/binary_spectrum.c -o build/spinspec.exe -lopenblas -lpsapi -lm
gcc -std=c11 -O3 -Wall -Wextra -Wpedantic desktop/ssp_read.c desktop/frequency_grid.c desktop/lorentz_fft.c -o build/ssp_read_window.exe -lgsl -lgslcblas -lm
cp build/ssp_read_window.exe build/ssp_read.exe
gcc -std=c11 -O3 -Wall -Wextra -Wpedantic desktop/grid_broaden.c desktop/lorentz_fft.c -o build/grid_broaden.exe -lgsl -lgslcblas -lm
cmake -S desktop/gui -B build/desktop-gui -G Ninja -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="$(cygpath -m /ucrt64)"
cmake --build build/desktop-gui
./build/desktop-gui/SpinSpecDesktop.exe
```

CLI: `build/spinspec.exe model.set spectrum.ssp --binary`. Ключ --binary обязателен для бинарного формата. Локальный рендер: `build/ssp_read_window.exe spectrum.ssp --window left right step fwhm spectrum.csv`. Выходные файлы создаются без перезаписи существующих. Рабочие каталоги тяжёлых расчётов пользователь размещает на диске F: (F:/SpinSpec-results), не коммитить их. Сборка ядра, локального рендера и GUI с чистого клона проверена CI через сценарий portable RC1; отдельные дополнительные CLI-утилиты из этого блока не входили в тест пакета.

### Групповые спектры и визуализация

Для заданного разбиения спинов O_g = sum_{i in g}(gamma_i/gamma_H) I_ix. По одной диагонализации вычисляются S_g=|<a|O_g|b>|^2 и S_total=|<a|sum_g O_g|b>|^2. Интерференция S_int=S_total-sum_g S_g может быть отрицательной. Суммирование ведётся по одинаковым парам энергетических уровней, без когерентного сложения различных переходов внутри вырожденных подпространств. Отдельные неотрицательные компоненты сохраняются как SSP v1 с общей таблицей уровней; интерференция вычисляется на общей частотной сетке. Проверены аналитические H–P, XA3 и численный многоспиновый эталон на NumPy. Групповые компоненты и природные изотопные смеси пока не объединяются.

- GUI выбирает полный частотный диапазон по крайним ненулевым AC-переходам всех запрошенных компонент; поля старого .set для размеров окна игнорируются при отображении. Автоматические отступы 15% с каждой стороны, не менее пяти FWHM, с ограничением частоты снизу нулём. Для отдельных групп используются диапазоны значимых линий; слабые удалённые переходы не удаляются из SSP. При слишком широком диапазоне показывается обзор интегральной силы в частотных интервалах (не лоренцевы высоты); увеличение масштаба запускает локальный рендер. Масштабирование X, Shift+колесо для Y, панорамирование, видимость компонент. Пользователь подтвердил работу последних исправлений масштабирования.
- Библиотека из 21 встроенной модели, личный каталог .set, автоматический запуск расчёта при выборе примера. Сохранение SVG и PNG реализовано; пользователь успешно экспортировал график 16 декабря, файл spectrum1.svg проверен на корректность XML, содержит векторные полилинии и текст. Запуск переносимого пакета на другом ПК подтверждён; итоговая проверка личной библиотеки ещё нужна.
- Постоянный каталог результатов в Settings. Индикаторы расчёта/рендера, предварительная оценка времени, RAM/commit и места на диске, предупреждение для больших систем. Четыре потока OpenBLAS. Недостаток доступного commit относительно консервативного бюджета блокирует запуск. При достаточном commit, но недостаточной физической RAM, требуется явное подтверждение предупреждения о возможной подкачке и существенном замедлении. Выделение памяти не гарантируется. Проверка Windows после изменения ещё предстоит.
- Отмена вычислений и рендера реализована в коммитах 273b381, 01e7596, df81e93. Для дочерних процессов изотопного помощника предусмотрен маркер отмены. Незавершённые файлы не удаляются автоматически; каталоги отменённых операций помечаются. При отмене рендера сохраняются завершённые SSP. Отмена обычного квантового расчёта проверена; отмену изотопных смесей и рендера ещё нужно проверить.
- Прямое суммирование лоренцевых линий доступно в CLI рендерере (--direct); автоматический выбор этого метода в GUI ещё не подключён.

### Контрольный расчёт Desktop, 15 декабря 2026 года

Версия интерфейса с отменой расчёта: df81e933b504526ff8103d4415b527fb635fc952. Пользователь загрузил TEP16_earth.set из библиотеки и выполнил расчёт в Windows. Полностью обогащённый образец, 15 протонов и один 31P, B=0.05 mT, FWHM=0.5 Hz, без отдельных операторов групп.

| Показатель | Результат |
| --- | ---: |
| Спинов | 16 |
| Размерность | 65536 |
| Наибольший блок | 12870 |
| Кандидатов на переходы | 565722720 |
| Предварительная оценка времени ядра | 700 s |
| Измеренное время ядра с запуском процесса | 647.008 s |
| Подготовка и построение спектра | 2.027 s |
| AC strength | 124223.088348078 |
| DC strength | 0 |
| Total strength | 124223.088348078 |
| Валидация SSP | PASSED |
| Сохранение силы на локальной сетке | PASSED |
| Оценка ошибки дискретизации одиночной линии | 0.0399998% |
| Far AC strength | 0 |

Сумма сил совпадает с прежним CLI-расчётом той же модели. Полный график отображён, интерфейс снова доступен. Первый запуск был штатно отменён после диагонализации наибольшего блока (178.6598 s): интерфейс показал Calculation cancelled и разрешил повторный расчёт. Сообщение Process crashed при принудительном завершении после штатного запроса отмены исправлено в коде 16 декабря; реальные аварии по-прежнему регистрируются. Проверка обновлённого интерфейса Windows ещё предстоит. Перед успешным запуском пользователь освободил 7.23 GiB доступной физической памяти. Рекомендуемый запас был 6.70 GiB, консервативная оценка места на диске 17.61 GiB. Эти числа — результаты одного конкретного теста, не универсальные требования или гарантия времени.

### Повторный контроль Desktop, 16 декабря 2026 года

По результатам демонстрации на Windows: для TEP16 в земном поле измерено время ядра 641.624 s, построения полного графика 2.847 s. Переключение локальных окон H и P заняло 0.263 и 0.305 s, изменение FWHM с 0.5 до 0.1 Hz — 0.298 s без повторной диагонализации. В последующих скриншотах при 3 T доступны локальные окна CH2, CH3, P (0.080, 0.073 и 0.081 s соответственно); полный журнал нового расчёта в сильном поле не проверен. AC strength земнопольной модели: 124223.088348078. Групповые **операторы** не проверены на 16 спинах; локальные окна не равнозначны групповым вкладам.

Заключительные изменения 16 декабря (GUI, формат SSP и квантовое ядро без изменений):

- Предпочтительный шаг детальной сетки min(0.01 Hz, FWHM/50): оценка границы ошибки дискретизации одиночной лоренцевой линии относительно её максимума не более 0.04%. Если сетка с 100 Hz защитными областями превышает лимит ~2 млн узлов, сохраняется предыдущий детальный шаг min(0.01 Hz, FWHM/10) с сообщением в журнале (до 1% указанной оценки). Если и он не помещается, используется обзор силы в 8192 интервалах. Для очень узких линий фиксированные защитные области или точность абсолютных частот могут ограничивать детальный режим. Оценку дискретизации не следует смешивать с отдельной оценкой ошибки далёких хвостов или с относительной ошибкой сложного суммарного спектра.
- При отмене расчёта подавляется только ожидаемая диагностика QProcess::Crashed; реальные аварии выводятся в журнал. При повторном рендере после отмены первоначального сканирования перестраивается меню частотных окон текущего SSP.
- Предупреждение о недостатке RAM, ограничение commit и численные значения обоих ресурсов в журнале реализованы.
- Локально выполнен тест `desktop/tests/test_preview_policy.cpp` с GCC C++17, строгими предупреждениями: проверены нормальная сетка, fallback, обзор, предел численной точности, численная аппроксимация лоренцевой линии и три исхода проверки памяти. Полная сборка Qt/MSYS2 и GUI-проверка изменения не выполнены в Linux-среде без Qt6 SDK; нужны на Windows.

### Сборка переносимого Windows RC1 — 16 декабря 2026 года

Подготовлена упаковка `desktop/packaging/build-portable.sh`: сборка UCRT64, четыре EXE в одном каталоге, развёртывание Qt и рекурсивная проверка PE-зависимостей, файл лицензии и сведения о версии. GUI сначала ищет численные инструменты рядом с собой, затем в родительском каталоге прежней сборки. Workflow `.github/workflows/desktop-windows.yml` запускается только на ветке `desktop-16spin` и публикует временный артефакт лишь после проверок CLI и запуска GUI с системным PATH. Это тестовый RC1, не публичный релиз. Сборка с чистого клона и smoke-тест Windows x64 успешно завершены для коммита `a23fb0ac07b075ceee3bf7502b4f8b8f4be6ebe0` ([CI](https://github.com/scleroze/SpinSpec/actions/runs/49785267985)). Артефакт [SpinSpecDesktop-1.0-rc1-win64.zip](https://github.com/scleroze/SpinSpec/actions/runs/49785267985/artifacts/16993303603) имеет размер 54927700 байт, SHA-256 `6188baa0e65e1ee6b0f1bb55ec727e0bd50ba8f5967c5c32bd624e148fab87c7`, хранится до 30 декабря 2026 года. Тест ядра H–P, валидация SSP, сохранение спектральной силы, локальный рендер и запуск GUI с системным PATH прошли успешно. Для первого расчёта на новом ПК следует выбрать существующий доступный для записи каталог результатов в Settings.

### Испытание автономной сборки RC1 на рабочем компьютере — 16 декабря 2026 года

Пользователь запустил переносимую сборку на менее мощном рабочем ПК Windows. Успешно выполнен полный 16-спиновый расчёт TEP16_earth.set, B=0.05 mT, FWHM=0.5 Hz, 15 протонов и 1 31P, полностью обогащённая система без отдельного расчёта групповых операторов.

| Показатель | Домашний ПК (16 декабря, прежняя сборка) | Рабочий ПК (RC1) |
| --- | ---: | ---: |
| Время ядра, s | 641.624 | 1485.749 |
| Полный график, s | 2.847 | 2.482 |
| Локальное окно 1H, s | 0.263 | 0.494 |
| Локальное окно 31P, s | 0.305 | 0.601 |
| AC strength | 124223.088348078 | 124223.088348078 |
| DC strength | 0 | 0 |

Рабочий расчёт занял 24 min 45.749 s (в 2.32 раза дольше домашнего). Одинаковая сумма сил в пределах отображённых цифр; SSP VALIDATION PASSED и Local grid strength conservation: PASSED для полного и локальных графиков. Оценка ошибки сетки около 0.04% максимума одиночной линии. Локальные окна перестраивались с Reusing saved transitions, без повторной диагонализации. Наблюдаемый полный спектр и локальные области соответствуют модели. Это проверка переносимости обычного 16-спинового режима, не доказательство побитового совпадения всех переходов и не тест групповых операторов, природных изотопных смесей или отмены на этом компьютере. Рабочий ПК (по снимкам диспетчера задач после расчёта): AMD Athlon 3000G with Radeon Vega Graphics, 3.50 GHz, 2 физических ядра / 4 логических процессора, L3 4 MiB; RAM 32 GB DDR4, 2400 MT/s, 2 из 4 DIMM-слотов, 29.9 GB доступно ОС после аппаратного резервирования 2.1 GB. На момент снимка доступно 20.8 GB RAM; это не измерение пикового потребления во время расчёта. Накопители SATA SSD (C:) и SATA HDD (D:); том результатов не установлен. Конфигурацию домашнего ПК предстоит записать. Сравнение времён ориентировочное, версии библиотек и условия нагрузки могут отличаться.

### До релиза SpinSpec Desktop 1.0

Функциональность заморожена. Обычный 16-спиновый расчёт через GUI и отмена обычного квантового расчёта подтверждены пользователем. Локальные окна H и P, изменение FWHM без диагонализации и экспорт после большого расчёта проверены 16 декабря. Пересобрать GUI с заключительными изменениями и проверить сетку, отмену, предупреждение Windows о памяти, запись и чтение личных моделей, отмену рендера и изотопного расчёта. Сборка с чистого клона, автономный пакет Windows и запуск на другом компьютере с расчётом 16 спинов успешно проверены. До публичного релиза проверить оставшиеся режимы, подготовить руководство и выполнить проверку лицензий и соответствующего исходного кода зависимостей. Подтверждение группового расчёта 16 спинов требует отдельной длительной проверки; успешный обычный расчёт не заменяет её.

Сканирование поля, несколько переменных изотопных положений, произвольное обогащение, спины выше 1/2 и квадрупольные взаимодействия отложены. Не изменять стабильный веб-релиз, не коммитить пользовательские результаты. Изменения Desktop вносить только в desktop-16spin.

---

## Проверенная реализация 1.2.0

- `bin/engine_matrix.c` строит полный гамильтониан спинов 1/2 размерности `2^N × 2^N`, распределяет базисные состояния по сохраняемой проекции `M_z`, проверяет межсекторные элементы и диагонализует каждый сектор через GSL. Исходные собственные векторы собираются в полном базисе. Это точная блочная диагонализация, без пренебрежения J-связями.
- Оптимизировано преобразование оператора наблюдения, `O = Σ(γ_k/γ_H) I_kx`. **Один и тот же гамма-взвешенный оператор** используется для обычного и группового спектров. Группы — части наблюдаемого оператора, а не исключение спинов из гамильтониана. `S_total = Σ_g S_g + S_interference`; интерференция может быть отрицательной.
- Проверенный benchmark вычислительного ядра на 9 спинах: ускорение ~22× при 3 Тл и ~49× при нуле относительно прежней реализации (конкретная система и оборудование; не универсальная гарантия). **Веб-лимит остаётся 8 спинов.**
- Интерфейс: одна FWHM, независимые X/Y-границы, автоматические окна, отрицательная Y-шкала, десятичные точка/запятая, выбор групп, скачивание CSV и обратная совместимость `.set`. После расчёта изменения только графика вызывают `POST /api/replot` и повторно используют переходы без диагонализации.
- Инвариантный DC при 0 Гц сохраняется в групповых CSV, отображается на схематическом обзоре частот и **может вносить вклад в локальные кривые**, если их окно охватывает 0 Гц. Это не самостоятельно измеренная AC-линия. Обычный график использует инвариантный `Sp_dc_00000.dat`.
- Интенсивности — относительные квадраты матричных элементов; популяции, подготовка, релаксация, последовательности импульсов и отклик приёмника не моделируются.

## Публичный сервер и проверка

- VPS: `/opt/nmr-web`, Caddy + `nmr-web.service`, FastAPI на `127.0.0.1:8000`.
- `GET /health` ответил `{"status":"ok"}`. **25 ноября 2026 года** проверены обычный расчёт, график и CSV; групповой расчёт, инвариантный CSV; `/api/replot` с сообщением `Spectrum redrawn without diagonalization.`.
- `/tutorial`, `/about`, `/ru`, `/tr`, `/changes` отвечали HTTP 200. Исправлены подписи: фотография спектров относится к **экспериментальному земнопольному ЯМР**, вдохновившему создание программы. Старый видеотуториал помечен как интерфейс до 1.2.
- **17 моделей** в примерах. На VPS при релизе сохранены существовавшие локальные `.set` — они отличались от исторических исходников GitHub. Сверка параметров с текущим репозиторием **остаётся открытой задачей**, их нельзя перезаписывать без проверки. Некоторые модели помечены `illustrative`/`reduced`: не выдавать их J-константы за независимо подтверждённые экспериментальные данные.
- Backup перед обновлением: `/opt/spinspec-before-1.2.Esu14u`; документы: `/opt/spinspec-docs-backup.z0oVe1`; исправление подписей: `/opt/spinspec-captions-backup.Vwo25g`.
- **Никогда не загружать** пользовательские jobs, журналы, конфигурации `.env` или административные токены в GitHub. Ранее раскрытый административный токен, если ещё действителен, следует ротировать **локально**, не публикуя новое значение.

## Релиз и продолжение работы

- Ветка `main`, `CITATION.cff` и release notes должны соответствовать тегу `v1.2.0`, создаваемому после CI. Старый Zenodo DOI `10.5281/zenodo.23696822` относится только к **v1.0.0**.
- Для воспроизводимости сохранять точную версию программы, входной `.set`, **назначения групп отдельно** (они не записываются в `.set`) и численные CSV.
- Версия 1.2.0 функционально заморожена; следующую версию 1.3 планировать после сбора обратной связи. Оставшиеся задачи: сверка примеров, литературная верификация J, новое видео, настройка защиты ветки.
- Исторический текст ниже оставить только для истории реализации, **не выполнять перечисленные там давно завершённые шаги**.

---

## История до 19 ноября 2026 года (архивная запись)

# SpinSpec — технический паспорт проекта

**Обновлено:** 2026-11-18  
**Версия ПО:** SpinSpec 1.1.0 (по состоянию обсуждения)  
**Назначение:** технический контекст для продолжения разработки, в том числе в новых чатах.

> **Правило:** этот документ — снимок подтверждённого состояния и планов, а не гарантия актуальности сервера. Перед правками сверять пути, службы и версии с текущей установкой. Не публиковать токены, SSH-ключи, пароли и пользовательские данные.

## 1. Назначение

SpinSpec моделирует спектры ЯМР на основе спинового гамильтониана: учитывает химические сдвиги, магнитное поле, скалярные J-взаимодействия, вычисляет собственные значения и векторы, частоты и интенсивности переходов. Поддерживаются расчёты от сильного до нулевого поля. В версии 1.1.0 добавлен расчёт вкладов отдельных групп спинов и интерференции между ними.

## 2. Архитектура веб-сервиса

- Публичная точка входа: **https://nmrspec.org**
- Размещение: Linux/VPS; обратный прокси **Caddy**; backend **FastAPI / Python 3**; вычислительное ядро на **C**, графики через Gnuplot.
- Каталог работающего приложения: `/opt/nmr-web/`.
- Служба: `nmr-web.service`, рабочий каталог `/opt/nmr-web/app`, запуск `/usr/bin/python3 /opt/nmr-web/app/app.py`.
- Backend слушает `127.0.0.1:8000` (подтверждено 2026-11-18).
- Тестовая копия: `/opt/spinspec-v1.1-test/`; отдельный порт `127.0.0.1:8001` (запущена вручную, HTTP 200 подтверждён 2026-11-18).

### Основные файлы и каталоги

| Путь относительно корня приложения | Назначение |
| --- | --- |
| `app/app.py` | FastAPI, API вычислений, обработка результатов |
| `templates/index.html` | Англоязычный интерфейс калькулятора |
| `templates/ru.html` | Русскоязычная страница (отдельный шаблон) |
| `templates/dev_spectrum.html` | Экспериментальный интерактивный просмотр спектра |
| `static/` | Статические ресурсы |
| `bin/engine_matrix` | Вычислительное ядро |
| `bin/matrix_graph` | График общего спектра |
| `bin/group_graph` | График групповых вкладов |
| `jobs/` | Результаты расчётных заданий |
| `examples/` | Примеры входных файлов |
| `logs/` | Журналы и аудит |

Сопутствующие исходники десктопного проекта: `engine_matrix.c/.h`, `matrix_graph.c/.h`, `GnuGraph.c`, `cre_SVG.c`, `Matrix_launcher.py`.

## 3. Критическая особенность тестовой установки

В исходной тестовой копии до исправления файл `/opt/spinspec-v1.1-test/app/app.py` содержал:

```python
BASE_DIR = Path("/opt/nmr-web")
```

**Исправлено и проверено 2026-11-18:** тестовый `app.py` использует `BASE_DIR = Path("/opt/spinspec-v1.1-test")`, `127.0.0.1:8001`; отсутствовавшие каталоги (включая `jobs/`) созданы. `python3 -m py_compile` выполнен без ошибок; `engine_matrix`, `matrix_graph`, `group_graph` присутствуют и исполняемы. Тестовый сервер вручную запущен командой `cd /opt/spinspec-v1.1-test/app && python3 app.py`; запрос `GET /` вернул HTTP 200. Работающую службу на 8000 не изменяли.

**Ограничение:** тестовый сервер пока запущен вручную, отдельная systemd-служба не создана, процесс может остановиться после завершения терминала.

Не изменять и не перезапускать публичную службу, пока тест не пройден.

## 4. API и групповые спектры

Основная точка: `POST /api/calculate`.

Параметр `observer_groups` задаёт идентификатор группы **для каждого спина в порядке входного файла**, например `"0 0 0 1"` для трёх протонов и одного фосфора.

API возвращает, среди прочего:

- `image_url`, `spectrum_url`, `result_url` — общий спектр и расчётные данные;
- `group_image_url` — график групповых вкладов;
- `group_spectrum_url` — CSV инвариантных сил переходов.

Файл `Sp_invariant_00000.csv` содержит `frequency_hz`, `total_strength`, `interference`, `strength_g0`, `strength_g1` и информацию об энергетических блоках. Для каждого перехода:

```text
total_strength = sum(strength_g*) + interference
```

Интерференция может быть отрицательной. Не интерпретировать сумму вкладов без интерференции как полный сигнал.

### Контрольный расчёт, 2026-11-18

Система `1H,1H,1H,31P` при `B=0`, `J(P,H)=11 Hz`, группы `0 0 0 1`.

| Частота | Полная сила | g0 | g1 | Интерференция |
| --- | ---: | ---: | ---: | ---: |
| 11 Hz | 0.17707399384059491 | 0.50001223846976861 | 0.081975607182504184 | -0.40491385181167788 |
| 22 Hz | 0.22134249230074357 | 0.62501529808721068 | 0.10246950897813026 | -0.50614231476459737 |

Значения соответствуют контрольной аналитической картине для XA3: ненулевые линии на 11 и 22 Hz. В CSV также встречаются нулечастотные записи и практически нулевые запрещённые переходы (порядка 1e-30).

Успешно проверено: HTTP 200 от API; присутствие всех пяти ссылок в ответе; получение `group_spectrum_00000.jpg` локально и через публичный домен (170976 байт в обоих случаях). **Это не заменяет визуальной проверки графика.**

## 5. Текущий HTML-интерфейс

`templates/index.html` уже содержит:

- контейнер `.page` с `grid-template-columns: 460px 1fr`;
- `.left-panel` с полной формой `#nmrForm`;
- `.right-panel` с `#previewImage` и `#groupPreviewImage`;
- поле `#observerGroups`, где группы вводятся вручную;
- клиентскую логику отправки `observer_groups` и отображения `group_image_url`.

Не удалять и не упрощать имеющиеся элементы формы: пользователь требует **сохранить все параметры, примеры, загрузку/сохранение .set, кнопки и интерактивный режим**.

## 6. Текущая задача: переработка интерфейса

1. **Слева** — вся существующая форма, фиксированная ширина **460 px** на широком экране, прокручиваемая независимо (**проверено в браузере**).
2. **Справа** — область изображения спектра занимает оставшуюся ширину и остаётся на месте при прокрутке параметров; при необходимости её содержимое прокручивается отдельно (**проверено в браузере**).
3. Адаптивная компоновка для небольших экранов.
4. Добавить удобный выбор групп спинов в форме вместо необходимости вручную набирать строку идентификаторов.
5. Определять **кандидатные** группы из `.set` по совпадению типа ядра/гиромагнитного отношения, химического сдвига и картины связей с остальными спинами; совпадение одного `gamma` или одной J-константы недостаточно для строгой магнитной эквивалентности.
6. Предусмотреть ручное исправление групп и передачу в существующий `observer_groups`.
7. Отображать вклад каждой группы, интерференцию (в том числе отрицательную) и общий спектр, сохраняя корректное физическое толкование.
8. Ориентироваться на функциональность десктопной версии, не менять без необходимости расчётное ядро.

### Статус задачи

**2026-11-18: компоновка установлена в тестовый `templates/index.html` и проверена через SSH-туннель в Chrome по `http://127.0.0.1:18001/` (локальный порт 18001 → серверный 8001).** CSS-маркер: `SPINSPEC_FIXED_LAYOUT`; на широком экране `grid-template-columns: 460px minmax(0, 1fr)` по смыслу (проверь фактическую строку CSS перед правками). При пробном расчёте отображался спектр примера 1,3,5-trifluorobenzene. Пользователь подтвердил, что ширина 460 px удобнее 40%. Существующие поля формы сохранены. **Публичный интерфейс не меняли.**

**Обновление 2026-11-18:** на тестовую установку загружен новый `index.html` с блоком *Group-resolved spectrum*: включение расчёта, *Auto-detect groups*, *Separate all spins*, выбор группы для каждого ядра и расширенный ввод ID. Пользователь подтвердил, что автоматическое разбиение работает и ручной выбор групп работает. Пример ручного выбора для шестиспиновой системы: `0 0 0 1 1 2` (спины 0–2, 3–4, 5). Ранее предполагавшаяся проблема с пропуском номера группы была ошибочной интерпретацией скриншота. **Не завершено:** основной график `previewImage` всё ещё отображает спектры отдельных спинов по `Displayed spin numbers`. Отдельный график групп `groupPreviewImage` находится ниже по странице; необходимо проверить его фактическое содержимое и реализовать удобное переключение между режимами *по ядрам / по группам* в правой области без изменения физического расчёта.

**Дополнение 2026-11-18:** тестовая страница показывает групповой график после исправления CSS, однако у него абсолютная ось частот (~8×10^7–2.2×10^8 Hz при B=5000 мТл), поэтому локальные J-линии практически не видны. Контрольный job `b53b103641f9` (TriEthyl Phosphate, 6 спинов, 5000 мТл): максимум в обычном `Sp_00000.dat` на 212889706.206348 Hz, в инвариантном `Sp_invariant_00000.csv` на 212889712.36139005 Hz. Это *максимумы по разным операторам наблюдения*, не тест тождественности одной линии. Новый экспериментальный `group_graph.c` подготовлен в чате и проверен GCC/синтетическим CSV, но **пока не установлен и не проверен реальным Gnuplot на сервере**. Идея: читать `Graph` и полуширину окна из `input.set`, получать точные центры из `Res_<spin>_<frame>.dat` (как обычный GnuGraph), строить по группам локальные окна `nu - nu0` и показывать суммарную кривую, группы и знаковую интерференцию. Изменение ограничено визуализатором без изменения ядра.

## 7. Порядок продолжения в новом чате

1. Прочитать этот файл и проверить фактическую версию в рабочем/тестовом каталогах.
2. Убедиться, что тестовый сервер на 8001 работает (он запускался вручную), а публичный сервер на 8000 не затронут.
3. Считать двухпанельную компоновку тестовой страницы согласованной (левая панель 460 px, отдельная прокрутка); при необходимости повторно проверить в браузере.
4. Реализовать автоматическое предложение групп и ручное редактирование.
5. Повторить контрольный расчёт H3–31P, проверить общий и групповой графики и CSV.
6. Только после проверки переносить изменения в рабочий сервис; обновить этот документ с датой, проверками и следующими задачами.

## 8. Безопасность и сопровождение

- Не хранить в репозитории административные токены, SSH-ключи, пароли, пользовательские расчётные данные или содержимое закрытых конфигураций.
- Административный токен службы был случайно выведен в терминальном отчёте в чате 2026-11-18; **необходимо ротировать его**, не копируя новое значение в чат.
- Перед заменой файлов делать резервные копии и фиксировать, какая версия установлена.
- После каждого значимого изменения актуализировать **дату, статус проверки и следующий шаг** в этом файле.

---
*Источник: последовательная проверка конфигурации и контрольных расчётов в чате проекта 18 ноября 2026 года. Неподтверждённые планы явно отмечены.*


**Групповой визуализатор, проверка 2026-11-18:** пользователь скомпилировал `group_graph_new.c` в `/opt/spinspec-v1.1-test/bin/group_graph_test` и проверил на job `d4d050e6dede` без пересчёта, получено `group_spectrum_00000.jpg (3 frequency windows, 3 groups)`. Затем `group_graph_test` установлен вместо прежнего `group_graph` (с резервной копией `group_graph.before-windowed-groups.bak`) в **тестовой** версии. Новый веб-расчёт дал три локальных частотных окна -20…+20 Гц с общим спектром, групповыми кривыми и знакопеременной интерференцией. В присланном скриншоте центры ¹H 21288.97128 и 21288.91248 Гц, ³¹P 8620.00000 Гц, то есть фактическое поле **0.5 мТл**, а не предполагавшиеся 0.05 мТл. Пользователю предложен новый тест при 0.05 мТл. Две протонные панели почти дублируются, так как разность центров ~0.059 Гц меньше ширины линии 0.5 Гц. **Предстоящее:** проверить слабопольный 0.05 мТл график, затем организовать переключатель обычного / группового изображений в UI и при необходимости улучшить подписи (Group вместо Spin). Публичный сайт без изменений.


**2026-11-19, CSV export task (prepared, NOT yet deployed):** User requested documented numerical export for both ordinary and group spectra. Studied real C-engine formats. Ordinary `Sp_00000.dat`: `n x1 x2 i j I`; last field `I` is product-basis lookup and should NOT be exposed as eigenstate-transition spin assignment. Prepared test-site Python patch to export `Sp_transitions_00000.csv` (`state_i,state_j,frequency_hz,relative_strength`), add `spectrum_csv_url` to FastAPI `JobResult`, a unified collapsible export widget that follows `Calculate contributions of spin groups`, and detailed EN site tutorial + brief RU site description. No numerical engine modifications. Existing group output `Sp_invariant_00000.csv` retains 9 base columns (`block_a,block_b,dim_a,dim_b,energy_a_hz,energy_b_hz,frequency_hz,total_strength,interference`) and `strength_gN` per group. Mode strengths have distinct operator normalizations; do not compare directly. Added full reference `docs/SPECTRUM_CSV_FORMAT.md` in GitHub commit ab49d1f89d071033a522f0b01222437fd5fa099b. The script is locally syntax checked and synthetic conversion tested, but has **NOT been run on the user's test server**. Need test with backups, restart test FastAPI only, verify both modes, then consider public deployment.


**CSV export verification 2026-11-19:** test patch installed in `/opt/spinspec-v1.1-test` (`app/app.py`, `templates/index.html`, `static/tutorial.html`, `templates/ru.html`); test FastAPI restarted PID `2134595`, HTTP GET `/` returned 200. `ensure_ordinary_csv` was executed manually on job `b9b9ced01522`, successfully created CSV with columns `state_i,state_j,frequency_hz,relative_strength` and meaningful sample rows. **Ordinary automatic CSV export confirmed** on new web job `198fb77cfb6e` at `/opt/spinspec-v1.1-test/jobs/198fb77cfb6e/Sp_transitions_00000.csv` (54 KB, created 2026-11-19 10:49 server time). **Group CSV and download links/tutorial not yet verified end-to-end**. Next: new web calculation with group option checked; inspect `Sp_invariant_00000.csv` (9 base columns plus strength_gN), then check links to documentation. Public site remains unchanged.


**2026-11-19, CSV exports end-to-end confirmed:** User verified successful browser downloads of BOTH ordinary `Sp_transitions_00000.csv` and grouped `Sp_invariant_00000.csv`, and existence of grouped auto-export at job `ef8d3373eeff` (170 KB) with three group columns. Numerically checked row `0,1`: `total_strength=0.56663863443933615`, `interference=-0.095885962485749987`, `strength_g0=0.0034877098620350187`, `strength_g1=0.65903688706305108`, `strength_g2=0` and equality. Both mode-specific export controls and tutorial link visible. **Next task:** on group mode auto-select one display representative per selected group instead of manual `Displayed spin numbers`; sample `0 0 1 1 1 2` with user Graph `0 2` should generate `Graph 0 2 5` with three plot windows, preserving manual Graph unchanged in ordinary mode. Also preserve coincident reference windows (especially at B=0). Candidate local test-only patch `/mnt/data/spinspec_group_windows_patch.py` created, syntax-checked on current app copy, compiled C and tested example grouping, but **not installed or server-tested**. It changes only `app/app.py` and `bin/group_graph_new.c`, creates backups, and does not restart services. User prefers step-by-step shell commands. Public website unchanged.


**2026-11-19, automatic group windows validated in browser:** User installed `/opt/spinspec-v1.1-test/spinspec_group_windows_patch.py`, which updated `app/app.py` and `bin/group_graph_new.c` with dated backups. Python `py_compile` passed; `gcc -O2 -Wall -Wextra -o group_graph_test group_graph_new.c -lm` passed cleanly; executable replaced **only in test** with backup. Verified test server process PID `2134595` on port 8001 before restart; screenshot after restart shows `Calculation completed` with **three separate group-resolved subplots** for group membership `0 0 1 1 1 2`, representatives spins `0,2,5`, with labels group 0, group 1, group 2. Reference frequencies in screenshot: group0 2128.84166 Hz, group1 2002.75580 Hz, group2 2128.85000 Hz. Distinct panels maintained despite group0 and group2 nearly overlapping in absolute frequency (0.00834 Hz difference). Group ordinary/manual-mode regression and exact-zero-field coincidence case **still to be tested**. Public nmrspec.org remains unchanged.


**2026-11-19, classified examples (repository only):** User requested new `.set` examples from past chat «Поиск J-couplıng данных», plus readable categorized list. Prior full chat numerical source **could not be retrieved for direct inspection**; 10 newly added `.set` are explicitly marked illustrative/reduced in `examples/catalog.json` and `examples/README.md`, and **J values and chemical shifts must be verified against source literature before treating them as reference data or including them in public scientific release**. Repository has 17 `.set` entries (7 earlier + 10 preliminary), grouped into basic spin systems, fluorinated organics, organophosphorus full spin sets, and organophosphorus reduced fragments; technical checks passed on spin count <=8, shift/gamma vector lengths, J pair index range and ordering, Graph indices/heights. Existing `1_3_5_Trifluoro_benzene.set` and `2_2_3_3_TetraFluoro_1-Propanol.set` reordered to protons first / fluorines later with consistent J index permutation; previously updated `2_2_2_TriFluoro_Ethanol.set` likewise. Added `scripts/update_example_catalog.py` to fetch 17 files, patch test-only `app/app.py` `/api/examples` and test HTML `loadExamples` to use `<optgroup>` categories, with backups and test-path safety check. **Not yet installed nor run on `/opt/spinspec-v1.1-test`**. Existing public deployment untouched. Next: download installer on user's VPS, run in test copy, restart test FastAPI only, visually test example dropdown, then scientific verification before publication.


**2026-11-19, classified examples installed and API checked in TEST:** Installer `scripts/update_example_catalog.py` fetched and successfully executed by user on `/opt/spinspec-v1.1-test`; backed up existing `.set`/`app.py`/`index.html` where changed, retained old two/three spins and previously updated trifluoroethanol. `python3 -m py_compile` passed. FastAPI test PID `2136191` verified cwd `/opt/spinspec-v1.1-test/app` then restarted as PID `2137241`. Test `GET /api/examples` returned **17 examples** grouped 2 Basic spin systems; 8 Fluorinated organic compounds; 2 Organophosphorus full spin sets; 5 Organophosphorus simplified fragments. **Browser visual QA of optgroup presentation and calculations remains pending**. New 10 illustrative/reduced examples still lack independently verified literature J constants; do not label scientifically validated or deploy as reliable reference data without verification. Public nmrspec.org remains unchanged. Next: browser QA, release announcement and production deployment with preservation of production BASE_DIR and port, prior to final live verification.


**2026-11-19, multilingual descriptions prepared (NOT deployed):** User requested a unified style and clear navigation for descriptions from calculator and landing panel; current calculator `EN | RU` mistakenly implies UI translation although RU was an independent description and EN returned to the English calculator. Created `static/about.css`, new `templates/about_en.html` and `templates/about_tr.html`, replaced repository `templates/ru.html` with aligned RU description of v1.1.0, and added `scripts/update_docs_nav.py`. The installer is **test-only** (requires `/opt/spinspec-v1.1-test` and `8001`), downloads pages/CSS from repository and surgically patches live test `app/app.py` for `/about` and `/tr` routes; existing `/ru` persists. It replaces misleading top calculator EN/RU navigation with documented `About: EN RU TR | Tutorial` links and adds v1.1 update notice inside calculator welcome; restyles `/tutorial` using shared CSS while preserving illustrated instructions; creates backups. **Not yet executed on test VPS, browser not validated, production site unchanged.** Important: repo's older `templates/index.html` and `app/app.py` must never overwrite newer test versions. After installing and QA, perform regression checks before production deployment.

