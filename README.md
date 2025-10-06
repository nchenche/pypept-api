```bash
# Development installation
pip install -e .

# With development dependencies
pip install -e ".[dev]"

# With test dependencies only
pip install -e ".[test]"
```

```bash
# Format code
black app/

# Sort imports
isort app/

# Run tests
pytest

# Type checking
mypy app/
```

