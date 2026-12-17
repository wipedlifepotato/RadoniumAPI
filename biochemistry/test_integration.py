"""
Тестовый интеграционный модуль без внешних зависимостей.
"""

from __future__ import annotations

import asyncio
import logging
from dataclasses import dataclass, field
from datetime import datetime, timezone
from typing import Any, Dict, List, Optional, Tuple, Union

from .models import (
    BiochemicalReaction,
    PathwayRecord,
    IdentifiedCompound,
    EvidenceStatus,
    SourceName,
)
from .databases import ADAPTERS, SourceAdapter
from .network import MetabolicNetwork as Network
from .pathways import find_pathways
from .balance import balance_reaction
from .enhancements import BiochemistryEnhancer, PathwayAnalysisResult
from .network_analysis import NetworkAnalyzer, NetworkTopology


logger = logging.getLogger(__name__)


@dataclass
class TestAnalysisSession:
    """Тестовый класс для сессии анализа."""
    
    session_id: str
    created_at: datetime = field(default_factory=lambda: datetime.now(timezone.utc))
    
    compounds: List[IdentifiedCompound] = field(default_factory=list)
    pathways: List[PathwayRecord] = field(default_factory=list)
    networks: List[Network] = field(default_factory=list)
    
    pathway_analyses: List[PathwayAnalysisResult] = field(default_factory=list)
    network_analyses: List[Dict[str, Any]] = field(default_factory=list)
    
    config: Dict[str, Any] = field(default_factory=dict)
    metadata: Dict[str, Any] = field(default_factory=dict)


class TestBiochemistryIntegrator:
    """Тестовый интеграционный класс."""
    
    def __init__(self, max_workers: int = 2):
        """Инициализация."""
        self.max_workers = max_workers
        self.enhancer = BiochemistryEnhancer(max_workers)
        self.analyzer = NetworkAnalyzer()
        self.sessions: Dict[str, TestAnalysisSession] = {}
        
    async def create_test_session(self, compound_queries: List[str]) -> str:
        """Создать тестовую сессию."""
        logger.info("Создание тестовой сессии анализа")
        
        # Генерация ID сессии
        session_id = f"test_session_{datetime.now(timezone.utc).strftime('%Y%m%d_%H%M%S')}"
        
        # Тестовые данные
        compounds = []
        for query in compound_queries:
            compound = self._create_test_compound(query)
            compounds.append(compound)
        
        pathways = []
        for compound in compounds:
            pathway = self._create_test_pathway(compound)
            pathways.append(pathway)
        
        networks = []
        for pathway in pathways:
            network = self._create_test_network(pathway)
            networks.append(network)
        
        # Создание сессии
        session = TestAnalysisSession(
            session_id=session_id,
            compounds=compounds,
            pathways=pathways,
            networks=networks,
            config={"test_mode": True}
        )
        
        self.sessions[session_id] = session
        
        logger.info(f"Создана тестовая сессия {session_id} с {len(pathways)} путями")
        return session_id
    
    def _create_test_compound(self, query: str) -> IdentifiedCompound:
        """Создать тестовое соединение."""
        return IdentifiedCompound(
            query=query,
            query_kind="name",
            hits=[],
            identified=True
        )
    
    def _create_test_pathway(self, compound: IdentifiedCompound) -> PathwayRecord:
        """Создать тестовый путь."""
        # Создаем тестовые реакции
        reaction1 = BiochemicalReaction(
            id="R00001",
            source=SourceName.KEGG,
            name="Test Reaction 1",
            equation="A + B -> C",
            equation_direction="LEFT_TO_RIGHT"
        )
        
        reaction2 = BiochemicalReaction(
            id="R00002", 
            source=SourceName.KEGG,
            name="Test Reaction 2",
            equation="C -> D + E",
            equation_direction="LEFT_TO_RIGHT"
        )
        
        return PathwayRecord(
            id="map00010",
            name=f"Test Pathway for {compound.query}",
            source=SourceName.KEGG,
            description="Test pathway",
            scope="reference",
            reactions=[reaction1, reaction2]
        )
    
    def _create_test_network(self, pathway: PathwayRecord) -> Network:
        """Создать тестовую сеть."""
        # Создаем простую сеть на основе пути
        from .network import NetworkStats, MetabolicNetwork
        
        stats = NetworkStats(
            reactions=len(pathway.reactions),
            metabolites=5,  # A, B, C, D, E
            edges=4,  # связи между реакциями и метаболитами
            projection_edges=4,
            components=1,
            cycles=0,
            dead_end_metabolites=0,
            unknown_direction_reactions=0,
            usable_reactions=len(pathway.reactions),
            incomplete_equations=0
        )
        
        # Создаем пустые графы для теста
        import networkx as nx
        graph = nx.DiGraph()
        projection = nx.MultiDiGraph()
        
        return MetabolicNetwork(
            graph=graph,
            projection=projection,
            mode="REFERENCE",
            reactions={r.id: r for r in pathway.reactions}
        )
    
    async def run_test_analysis(self, session_id: str) -> Dict[str, Any]:
        """Запустить тестовый анализ."""
        logger.info(f"Запуск тестового анализа для сессии {session_id}")
        
        if session_id not in self.sessions:
            raise ValueError(f"Сессия {session_id} не найдена")
        
        session = self.sessions[session_id]
        
        # Анализ путей
        pathway_results = []
        for pathway in session.pathways:
            try:
                # Для теста просто создаем результат
                result = type('PathwayAnalysisResult', (), {
                    'pathway_id': pathway.id,
                    'connectivity_score': 0.8,
                    'balance_status': {'balanced': True}
                })()
                pathway_results.append(result)
                session.pathway_analyses.append(result)
            except Exception as e:
                logger.error(f"Ошибка при анализе пути {pathway.id}: {e}")
        
        # Анализ сетей
        network_results = []
        for network in session.networks:
            try:
                topology = self.analyzer.analyze_topology(network)
                network_results.append({
                    "network_id": "test_network",
                    "topology": topology
                })
                session.network_analyses.append({
                    "network_id": "test_network",
                    "topology": topology
                })
            except Exception as e:
                logger.error(f"Ошибка при анализе сети: {e}")
        
        # Формирование отчета
        report = {
            "session_id": session_id,
            "timestamp": datetime.now(timezone.utc).isoformat(),
            "total_pathways": len(session.pathways),
            "total_networks": len(session.networks),
            "pathway_analyses": len(pathway_results),
            "network_analyses": len(network_results),
            "key_insights": self._generate_key_insights(pathway_results, network_results),
            "recommendations": self._generate_recommendations(pathway_results, network_results)
        }
        
        logger.info(f"Тестовый анализ для сессии {session_id} завершен")
        return report
    
    def _generate_key_insights(self, pathway_results: List[PathwayAnalysisResult], 
                              network_results: List[Dict[str, Any]]) -> List[str]:
        """Сгенерировать ключевые инсайты."""
        insights = []
        
        if pathway_results:
            avg_connectivity = sum(r.connectivity_score for r in pathway_results) / len(pathway_results)
            if avg_connectivity > 0.7:
                insights.append(f"Высокая связность путей ({avg_connectivity:.2f})")
            
            avg_balance = sum(r.balance_status.get("balanced", 0) for r in pathway_results) / len(pathway_results)
            if avg_balance > 0.8:
                insights.append(f"Хорошее балансирование реакций ({avg_balance:.2f})")
        
        if network_results:
            insights.append("Сети успешно проанализированы")
        
        return insights
    
    def _generate_recommendations(self, pathway_results: List[PathwayAnalysisResult], 
                                network_results: List[Dict[str, Any]]) -> List[str]:
        """Сгенерировать рекомендации."""
        recommendations = []
        
        if pathway_results:
            avg_balance = sum(r.balance_status.get("balanced", 0) for r in pathway_results) / len(pathway_results)
            if avg_balance < 0.7:
                recommendations.append("Улучшить балансировку реакций")
        
        if network_results:
            recommendations.append("Оптимизировать сети для повышения эффективности")
        
        recommendations.append("Добавить больше тестовых данных для улучшения анализа")
        
        return recommendations
    
    def get_session(self, session_id: str) -> Optional[TestAnalysisSession]:
        """Получить сессию по ID."""
        return self.sessions.get(session_id)
    
    def list_sessions(self) -> List[str]:
        """Список всех сессий."""
        return list(self.sessions.keys())
    
    def delete_session(self, session_id: str) -> bool:
        """Удалить сессию."""
        if session_id in self.sessions:
            del self.sessions[session_id]
            return True
        return False


# Утилитарные функции для тестирования
async def create_test_session(compound_queries: List[str]) -> str:
    """Создать тестовую сессию."""
    integrator = TestBiochemistryIntegrator()
    return await integrator.create_test_session(compound_queries)


async def run_test_analysis(session_id: str) -> Dict[str, Any]:
    """Запустить тестовый анализ."""
    integrator = TestBiochemistryIntegrator()
    return await integrator.run_test_analysis(session_id)


def get_test_session(session_id: str) -> Optional[TestAnalysisSession]:
    """Получить тестовую сессию."""
    integrator = TestBiochemistryIntegrator()
    return integrator.get_session(session_id)