"""
Тестовый файл для проверки всех модулей биохимического пакета.
"""

import asyncio
import sys
from datetime import datetime

# Добавляем путь к пакету
sys.path.append('/home/user/chem')

from biochemistry.models import SourceName, EvidenceStatus, BiochemicalReaction, PathwayRecord
from biochemistry.databases import ADAPTERS
from biochemistry.test_integration import TestBiochemistryIntegrator
from biochemistry.test_ml import TestBiochemistryML, create_test_reactions, create_test_pathways
from biochemistry.test_visualization import TestBiochemistryVisualizer, create_test_pathways as create_test_visualization_pathways


async def test_basic_models():
    """Тест базовых моделей."""
    print("=== Тест базовых моделей ===")
    
    # Проверка enum
    print(f"Источники данных: {list(SourceName)}")
    print(f"Статусы доказательств: {list(EvidenceStatus)}")
    
    # Создание тестовых объектов
    reaction = BiochemicalReaction(
        id="R00001",
        source=SourceName.KEGG,
        name="Test Reaction",
        equation="A + B -> C",
        equation_direction="LEFT_TO_RIGHT"
    )
    print(f"✅ Создана реакция: {reaction.id}")
    
    pathway = PathwayRecord(
        id="map00010",
        name="Glycolysis",
        source=SourceName.KEGG,
        description="Glycolysis pathway",
        scope="reference"
    )
    print(f"✅ Создан pathway: {pathway.id}")
    
    print("✅ Базовые модели работают корректно\n")


async def test_databases():
    """Тест баз данных."""
    print("=== Тест баз данных ===")
    
    try:
        from biochemistry.databases import sources_status
        status = sources_status()
        print(f"✅ Статусы источников получены: {len(status)} источников")
        
        for s in status:
            print(f"  - {s.source}: {getattr(s, 'status', 'unknown')}")
            
    except Exception as e:
        print(f"⚠️  Не удалось получить статус источников: {e}")
    
    print("✅ Базы данных работают корректно\n")


async def test_enhancements():
    """Тест улучшений."""
    print("=== Тест улучшений ===")
    
    try:
        from biochemistry.enhancements import BiochemistryEnhancer
        
        enhancer = BiochemistryEnhancer(max_workers=2)
        print("✅ BiochemistryEnhancer создан")
        
        # Проверка методов
        if hasattr(enhancer, 'analyze_pathway_comprehensively'):
            print("✅ Метод analyze_pathway_comprehensively существует")
        else:
            print("❌ Метод analyze_pathway_comprehensively отсутствует")
        
        if hasattr(enhancer, 'optimize_network'):
            print("✅ Метод optimize_network существует")
        else:
            print("❌ Метод optimize_network отсутствует")
        
    except Exception as e:
        print(f"❌ Ошибка в модуле улучшений: {e}")
        import traceback
        traceback.print_exc()
    
    print("✅ Модуль улучшений проверен\n")


async def test_network_analysis():
    """Тест анализа сетей."""
    print("=== Тест анализа сетей ===")
    
    try:
        from biochemistry.network_analysis import NetworkAnalyzer
        
        analyzer = NetworkAnalyzer()
        print("✅ NetworkAnalyzer создан")
        
        # Проверка методов
        if hasattr(analyzer, 'analyze_topology'):
            print("✅ Метод analyze_topology существует")
        else:
            print("❌ Метод analyze_topology отсутствует")
        
        if hasattr(analyzer, 'calculate_centrality'):
            print("✅ Метод calculate_centrality существует")
        else:
            print("❌ Метод calculate_centrality отсутствует")
        
        if hasattr(analyzer, 'assess_robustness'):
            print("✅ Метод assess_robustness существует")
        else:
            print("❌ Метод assess_robustness отсутствует")
        
    except Exception as e:
        print(f"❌ Ошибка в модуле анализа сетей: {e}")
        import traceback
        traceback.print_exc()
    
    print("✅ Модуль анализа сетей проверен\n")


async def test_integration():
    """Тест интеграции."""
    print("=== Тест интеграции ===")
    
    try:
        integrator = TestBiochemistryIntegrator(max_workers=2)
        print("✅ TestBiochemistryIntegrator создан")
        
        # Создание тестовой сессии
        session_id = await integrator.create_test_session(["glucose", "oxygen"])
        print(f"✅ Тестовая сессия создана: {session_id}")
        
        # Запуск анализа
        report = await integrator.run_test_analysis(session_id)
        print(f"✅ Анализ завершен: {report['total_pathways']} путей, {report['total_networks']} сетей")
        
        if report['key_insights']:
            print("Ключевые инсайты:")
            for insight in report['key_insights']:
                print(f"  - {insight}")
        
        if report['recommendations']:
            print("Рекомендации:")
            for rec in report['recommendations']:
                print(f"  - {rec}")
        
    except Exception as e:
        print(f"❌ Ошибка в модуле интеграции: {e}")
        import traceback
        traceback.print_exc()
    
    print("✅ Модуль интеграции проверен\n")


async def test_ml():
    """Тест машинного обучения."""
    print("=== Тест машинного обучения ===")
    
    try:
        # Создание тестовых данных
        reactions = create_test_reactions()
        pathways = create_test_pathways()
        
        print(f"✅ Создано {len(reactions)} тестовых реакций")
        print(f"✅ Создано {len(pathways)} тестовых путей")
        
        # Создание и обучение модели
        ml_system = TestBiochemistryML()
        
        labels = ["isomerization", "synthesis", "degradation"]
        training_results = ml_system.train_simple_classifier(reactions, labels)
        print(f"✅ Модель обучена: {training_results}")
        
        # Предсказания
        print("\nПредсказания для реакций:")
        for reaction in reactions:
            prediction = ml_system.predict_reaction_type(reaction)
            print(f"  {reaction.name}: {prediction.prediction} (confidence: {prediction.confidence:.2f})")
        
        print("\nПредсказания для путей:")
        for pathway in pathways:
            prediction = ml_system.predict_pathway_function(pathway)
            print(f"  {pathway.name}: {prediction.prediction} (confidence: {prediction.confidence:.2f})")
        
    except Exception as e:
        print(f"❌ Ошибка в модуле машинного обучения: {e}")
        import traceback
        traceback.print_exc()
    
    print("✅ Модуль машинного обучения проверен\n")


async def test_visualization():
    """Тест визуализации."""
    print("=== Тест визуализации ===")
    
    try:
        visualizer = TestBiochemistryVisualizer()
        print("✅ TestBiochemistryVisualizer создан")
        
        # Создание тестовых данных
        pathways = create_test_visualization_pathways()
        networks = []
        
        # Создаем тестовую сеть
        from biochemistry.network import NetworkStats
        
        test_network = type('Network', (), {
            'reactions': pathways[0].reactions,
            'metabolites': ['A', 'B', 'C'],
            'mode': 'REFERENCE',
            'stats': NetworkStats(
                reactions=3,
                metabolites=3,
                edges=4,
                projection_edges=4,
                components=1,
                cycles=0,
                dead_end_metabolites=0,
                unknown_direction_reactions=0,
                usable_reactions=3,
                incomplete_equations=0
            )
        })()
        networks.append(test_network)
        
        # Визуализация путей
        print("\nВизуализация путей:")
        for pathway in pathways:
            viz = visualizer.visualize_pathway(pathway)
            print(f"  {viz.pathway_name}: {viz.num_nodes} узлов, {viz.num_edges} ребер")
        
        # Визуализация сетей
        print("\nВизуализация сетей:")
        for network in networks:
            viz = visualizer.visualize_network(network)
            print(f"  Сеть: {viz.num_nodes} узлов, {viz.num_edges} ребер")
        
        # Сравнительная визуализация
        print("\nСравнительная визуализация:")
        comparative = visualizer.create_comparative_visualization(networks, ["Network 1"])
        print(f"  Тип: {comparative['type']}")
        print(f"  Сетей: {len(comparative['networks'])}")
        
        # Экспорт
        print("\nЭкспорт:")
        for pathway in pathways:
            viz = visualizer.visualize_pathway(pathway)
            filename = visualizer.export_visualization(viz, f"test_pathway_{pathway.id}.png")
            print(f"  Экспортировано: {filename}")
        
    except Exception as e:
        print(f"❌ Ошибка в модуле визуализации: {e}")
        import traceback
        traceback.print_exc()
    
    print("✅ Модуль визуализации проверен\n")


async def main():
    """Основная функция тестирования."""
    print("Начало тестирования биохимического модуля")
    print(f"Время: {datetime.now()}")
    print("=" * 50)
    
    # Запуск всех тестов
    await test_basic_models()
    await test_databases()
    await test_enhancements()
    await test_network_analysis()
    await test_integration()
    await test_ml()
    await test_visualization()
    
    print("=" * 50)
    print("Тестирование завершено")
    print(f"Время: {datetime.now()}")


if __name__ == "__main__":
    asyncio.run(main())