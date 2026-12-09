"""Kinetic (fitted) scintillation models of rare-gas mixtures on Garfield hLevels files."""

from .model import Model, Prediction, available_models, interpolate, load_model, predict

__all__ = ["Model", "Prediction", "available_models", "interpolate", "load_model", "predict"]
