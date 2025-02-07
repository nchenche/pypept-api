#!/usr/bin/env python

from setuptools import find_packages, setup

VERSION = "0.0.0"

requires = [
    "flask==3.0.2",
    "flask-cors==4.0.0",
    "lxml==5.3.0"
]



setup(
    name="pypeptAPI",
    version=VERSION,
    author="nche",
    description="API to handle pyPept database and interfacing with pyPept core logic.",
    packages=find_packages(include=['app', 'app.*']),
    zip_safe=False,
    install_requires=requires,
    # include_package_data=True,
    # package_data={"templates": ["**"]},
)
