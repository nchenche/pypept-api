import datetime
from flask import Blueprint, request, jsonify
from pymongo.errors import PyMongoError

from pypeptdb.log import get_logger
logger = get_logger(__name__)

bp = Blueprint('structures', __name__)

