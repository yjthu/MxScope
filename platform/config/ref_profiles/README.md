厂商导出的细胞类型 profile（第三方数据，不随安装包分发）。

取法：
  python platform/scripts/fetch_ref_profiles.py --list
  python platform/scripts/fetch_ref_profiles.py --profile Kidney_1k

用途：platform/scripts/ref_check.py 做「同平台粗谱系核对」，结果写进
runs/<id>/reference_check.json，报告在注释章末显示，不参与裁决。
