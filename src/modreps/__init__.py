"""Modular representations of matrix algebras over finite fields."""

from modreps.examples import load_magma_input
from modreps.morphism import RepresentationMorphism
from modreps.representation import ModularRepresentation

__all__ = ["ModularRepresentation", "RepresentationMorphism", "load_magma_input"]
