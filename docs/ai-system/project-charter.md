# Project Charter

## Project Summary

- **Project name:** Ethermo 2
- **Archetype:** generic
- **Origin:** scope-first
- **Versioning mode:** semver-per-plan

## Goals

Создать проект заново на C++. Подробное назначение и функциональные требования
уточняются перед планированием продукта.

## Deliverables

- Начальная структура проекта и сборка через CMake.
- Продуктовая функциональность после уточнения требований.

## Chosen Stack

- **Language and build system:** C++ и CMake.
- **Package manager:** other; конкретный менеджер зависимостей пока не выбран.
- **Confidence:** 10/10: выбор C++ и CMake подтверждён пользователем.

## Domains And Agent Map

| Domain | Agent | Responsibilities | Intended Ownership | Dependencies |
|---|---|---|---|---|
| Приложение | dev-app | C++ и конфигурация CMake | src/**, CMakeLists.txt | — |

Зона владения предварительная и уточняется после создания структуры.

## Constraints

- Не выдумывать команды сборки и проверок до создания проекта.

## Bootstrap Expectations

- Создать каркас C++ и конфигурацию CMake.
- Добавить команды сборки и подходящих проверок, затем обновить конфигурацию установки.
- Создать VERSION с начальной версией 0.1.0 и CHANGELOG.md.
- Добавить минимальную автоматическую проверку, если она применима.

## Open Questions

- Назначение, функциональность, платформы и требования проекта.
- Менеджер зависимостей и конкретные команды проверок.
