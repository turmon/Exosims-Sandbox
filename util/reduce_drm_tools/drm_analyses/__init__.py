r'''drm_analyses: one module per DRM analysis

Each module defines an Analysis subclass (see ../framework.py) giving its
name, the output tables it feeds, and analyze(ctx), which turns one DRM into
a dict of results.  The list of analyses that are run is in ../registry.py.
'''
