# Retrosynthesis Engine Evaluation Notes

Дата проверки: **2026-12-01**  
Режим: исследование без изменений кода, зависимостей, Docker и API.

Этот документ сохраняет результаты предварительной оценки AiZynthFinder и
ASKCOS для будущих этапов. Это не решение об интеграции и не подтверждение
совместимости конкретных моделей или данных.

## Профиль проекта и целевой машины

- Основное приложение: FastAPI + RDKit, синхронные HTTP-обработчики.
- Запуск: один Uvicorn-процесс через `main.py`.
- Фоновые очереди и worker-инфраструктура в проекте не обнаружены.
- Docker: `python:3.13-slim`; зависимости в `reqs.txt` не зафиксированы.
- Текущий `/rdkit/api/retrosynthesis` остаётся RECAP-фрагментацией, а не
  полноценным синтетическим planner.
- Целевая машина: Intel Core i5-6400, 4 физических ядра, 24 GB RAM.

Практический вывод: будущий planner нельзя добавлять в основной Python 3.13
процесс без отдельной проверки совместимости. Для этой машины нужен CPU-first
вариант с ограниченными глубиной, временем, числом маршрутов и параллелизмом.
Публичные заявления о том, что движок «запускается на CPU», сами по себе не
доказывают приемлемое время ответа или расход памяти на i5-6400.

## AiZynthFinder

Проверенная версия: **4.4.1**.

Установленные возможности:

- Python API через `AiZynthFinder`;
- MCTS и альтернативный Retro* search;
- expansion policy и optional filter policy;
- stock lookup, включая custom stock query;
- ограничения глубины, итераций и времени;
- извлечение нескольких маршрутов и экспорт дерева.

Ключевое ограничение: `pyproject.toml` версии 4.4.1 требует Python
`>=3.10,<3.13` и RDKit `^2023.9.1`. Текущий проект использует Python 3.13 и
локально проверенный RDKit 2026.03.1. Совместимость в одном environment не
подтверждена.

Для работы нужны model/template artifacts и stock. Публичные model/data
пакеты упоминаются в README и документации, но лицензии каждой конкретной
модели, template-подборки и stock необходимо проверить до распространения
Docker-образа или коммерческого использования.

Источники:

- https://molecularai.github.io/aizynthfinder/
- https://molecularai.github.io/aizynthfinder/python_interface.html
- https://molecularai.github.io/aizynthfinder/configuration.html
- https://molecularai.github.io/aizynthfinder/stocks.html
- https://molecularai.github.io/aizynthfinder/howto.html
- https://raw.githubusercontent.com/MolecularAI/aizynthfinder/master/pyproject.toml
- https://raw.githubusercontent.com/MolecularAI/aizynthfinder/master/LICENSE
- https://raw.githubusercontent.com/MolecularAI/aizynthfinder/master/README.md

## ASKCOS

Актуальная линия: **ASKCOSv2**, распределённая по нескольким GitLab-
репозиториям. Старый GitHub ASKCOS v0.4.1 нельзя использовать как единственный
источник для оценки текущей архитектуры.

Установленные возможности:

- Interactive Path Planner;
- Tree Builder на MCTS;
- one-step retrosynthesis и retro model services;
- stock/buyables lookup;
- API Gateway на FastAPI;
- synchronous и asynchronous API paths;
- partial deployment и backend-only deployment.

ASKCOSv2 требует отдельный набор сервисов и данных. MCTS tree-search зависит от
нескольких retro/backend services и не выглядит как лёгкая библиотека для
встраивания в текущий процесс.

Официальный core README указывает ориентиры: минимум 4 CPU cores и 32 GB RAM
для полной deployment. Для урезанного retro-only профиля точный минимальный
расход RAM не установлен. Поэтому запуск на i5-6400/24 GB нужно считать
отдельной экспериментальной задачей, а не гарантированной конфигурацией.

README ASKCOS отдельно предупреждает, что лицензия кода не распространяется
автоматически на trained models и data; для старой публичной линии указаны
CC BY-NC-SA и non-commercial restrictions. Для актуальных artifacts нужна
проверка конкретных файлов.

Источники:

- https://askcos-docs.mit.edu/
- https://askcos-docs.mit.edu/guide/2-Basic-Usage/2.2-Interactive-planning-for-a-given-target-molecule.html
- https://askcos-docs.mit.edu/guide/2-Basic-Usage/2.3-Automatic-planning-using-MCTS-for-a-given-target-molecule.html
- https://askcos-docs.mit.edu/guide/3-Advanced-Usage/3.7-Using-the-APIs-directly.html
- https://askcos-docs.mit.edu/guide/4-Deployment/4.1-Customizing-local-deployment.html
- https://askcos-docs.mit.edu/guide/4-Deployment/4.2-Standalone-deployment-of-individual-modules.html
- https://gitlab.com/mlpds_mit/askcosv2/askcos2_core
- https://raw.githubusercontent.com/ASKCOS/ASKCOS/master/README.md

## Предварительное решение

Статус: **NEEDS FURTHER INVESTIGATION**.

AiZynthFinder выглядит предпочтительнее для будущего CPU-first prototype из-за
более узкой Python API и меньшей архитектурной поверхности, но только в
отдельном Python environment/container. ASKCOS подходит скорее как внешний
многосервисный deployment, если нужны его API, Tree Builder и buyables/data
слой, но для i5-6400/24 GB риск ресурсов и сопровождения выше.

До решения о движке обязательны:

1. проверка лицензий конкретных models/templates/stock;
2. воспроизводимый CPU benchmark на i5-6400 или эквиваленте;
3. измерение peak RSS, времени, глубины и числа найденных маршрутов;
4. проверка поведения при отсутствии stock и при timeout;
5. отдельное согласование adapter/service architecture.

Никаких моделей и датасетов на исследовательском этапе не скачивать.
